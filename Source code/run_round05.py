"""Replay the frozen four-cohort and 33-cancer analyses. P2 outcomes stay unopened."""
import argparse,hashlib,json,os,subprocess,sys
from datetime import datetime,timezone
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
from run import ROOT,CODE,digest
OUT=ROOT/"Results/round05"

def inventory():
    paths=[p for sub in ["P1","P3"] for p in (OUT/sub).rglob("*") if p.is_file()]
    paths.extend([OUT/"renal_endpoints.tsv",OUT/"verification.json"])
    return {p.relative_to(ROOT).as_posix():digest(p) for p in sorted(paths)}

def renal():
    a=pd.read_csv(ROOT/"Results/renal/OS_fits.tsv",sep="\t")
    a=a[a.adjusted & a.method.eq("ssGSEA") & a.term.eq(a.model.str.split("+",regex=False).str[0])].rename(columns={"cohort":"cancer","lower95":"lo","upper95":"hi"}).assign(endpoint="OS",data_series="initial_renal")
    b=pd.read_csv(ROOT/"Results/round04/T1/Cox_models.tsv",sep="\t")
    b=b[b.adjusted & b.method.eq("ssGSEA") & b.cancer.isin(["KIRC","KIRP","KICH"])].assign(data_series="PanCanAtlas")
    cols=["cancer","endpoint","data_series","model","n","events","status","HR","lo","hi"]
    pd.concat([a,b]).loc[:,cols].sort_values(["cancer","model","endpoint"]).to_csv(OUT/"renal_endpoints.tsv",sep="\t",index=False)

def check():
    for name in ["r05_P1_lock","r05_mapping_correction_lock","r05_P2_lock","r05_P3_lock","r05_input_lock"]:
        rec=json.loads((ROOT/"Protocol"/(name+".json")).read_text(encoding="utf8"))
        for path,h in rec["sha256"].items():
            if digest(ROOT/path)!=h:raise ValueError("Input changed: "+path)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--check",action="store_true");ap.add_argument("--replay",action="store_true");a=ap.parse_args();check()
    if a.check:return
    reference=inventory() if a.replay else {}
    now=lambda:datetime.now(timezone.utc).isoformat()
    begin=now()
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    def execute(file):
        subprocess.run([sys.executable,"-B","-X","utf8",str(CODE/file)],cwd=ROOT,env=env,check=True)
    def cells():
        execute("r05_cells.py");execute("r05_p1.py")
    with ThreadPoolExecutor(2) as ex:
        jobs=[ex.submit(cells),ex.submit(execute,"r05_p3.py")]
        for j in jobs:j.result()
    renal();execute("r05_audit.py")
    if a.replay:
        actual=inventory();changed=sorted(k for k in set(reference)|set(actual) if actual.get(k)!=reference.get(k))
        record={"start_utc":begin,"finish_utc":now(),"scope":"All P1 and P3 outputs, historical renal endpoint comparison and independent numerical verification. P0 search results and P2 resource files are dated snapshots, not re-queried.","files":len(actual),"identical":len(actual)-len(changed),"changed":changed,"sha256_before":reference,"sha256_after":actual}
        (OUT/"replay_receipt.json").write_text(json.dumps(record,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
        if changed:raise ValueError(changed)
        print("Identical analysis outputs:",len(actual))
if __name__=="__main__":main()
