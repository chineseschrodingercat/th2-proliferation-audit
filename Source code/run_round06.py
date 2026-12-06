"""Replay the ten-cancer audit and the preregistered held-out P2 test."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
import json,os,subprocess,sys
from r06_inputs import ROOT,OUT,PROTOCOL,verify_lock
from run import CODE,digest

def check(part):
    names=["r06_design_lock"]
    if part in ["P1","all"]:names.extend(["r05_P1_lock","r05_mapping_correction_lock","r06_cohorts_lock"])
    if part in ["P2","all"]:names.extend(["r05_P2_lock","r06_P2_exposure_lock"])
    for nm in names:verify_lock(PROTOCOL/(nm+".json"))

def files(part):
    paths=[p for k in (["P1","P2"] if part=="all" else [part]) for p in (OUT/k).rglob("*") if p.is_file()]
    if part=="all" and (OUT/"verification.json").exists():paths.append(OUT/"verification.json")
    return {p.relative_to(ROOT).as_posix():digest(p) for p in sorted(paths)}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--part",choices=["all","P1","P2"],default="all");ap.add_argument("--check",action="store_true");ap.add_argument("--replay",action="store_true")
    a=ap.parse_args();check(a.part)
    if a.check:return
    t=datetime.now(timezone.utc).isoformat();before=files(a.part) if a.replay else {}
    if a.replay and not before:raise ValueError("Replay requires a completed baseline")
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    def execute(file):subprocess.run([sys.executable,"-B","-u","-X","utf8",str(CODE/file)],cwd=ROOT,env=env,check=True)
    with ThreadPoolExecutor(2) as pool:
        jobs=[pool.submit(execute,"r06_"+s+".py") for s in (["P1","P2"] if a.part=="all" else [a.part])]
        for j in jobs:j.result()
    if a.part in ["all","P2"]:execute("r06_P2_diagnostic.py")
    if a.part=="all":execute("r06_verify.py")
    if a.replay:
        after=files(a.part);changed=[k for k in sorted(set(before)|set(after)) if before.get(k)!=after.get(k)]
        record=dict(part=a.part,started_utc=t,finished_utc=datetime.now(timezone.utc).isoformat(),files=len(after),identical=sum(before.get(k)==v for k,v in after.items()),changed=changed,
                    scope="Numerical analyses from frozen per-cell UMI inputs, prior four frozen aggregations, TCGA/DepMap inputs and source/blind-defined held-out signatures; internet acquisition is not repeated.",before=before,after=after)
        path=OUT/("replay_receipt.json" if a.part=="all" else "replay_"+a.part+".json")
        path.write_text(json.dumps(record,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
        if changed:raise ValueError(changed)
        print("Byte-identical outputs:",len(after),flush=True)
if __name__=="__main__":main()
