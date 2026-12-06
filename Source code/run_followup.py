"""Reproduce the post-launch renal, trial and drug perturbation analyses."""
import argparse
import json
import subprocess
import sys

from run import CODE, ROOT, digest, inputs, lockcheck


def launch(script):
    runner = ["Rscript","--vanilla"] if script.endswith(".R") else [sys.executable,"-B","-X","utf8"]
    subprocess.run([*runner,str(CODE/script)],check=True,cwd=ROOT)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch",action="store_true")
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    inputs(args.fetch)
    inputs(args.fetch,"followup_source_manifest.tsv")
    for name in ["renal_followup","cdk46_public_data","cdk46_external","IMmotion150_PFS"]:
        lock=json.loads((ROOT/"Protocol"/(name+"_lock.json")).read_bytes())
        if digest(ROOT/lock["protocol"])!=lock["sha256"]:
            raise ValueError(f"Changed protocol: {name}")
    if not args.check:
        prerequisites=["Results/renal/Ricketts_S1_patient_match.tsv","Results/renal/IMmotion150_scores.tsv",
                       "Data/derived/definitions/renal_panels.json"]
        if any(not (ROOT/p).exists() for p in prerequisites):
            launch("run.py")
        lockcheck()
        for script in ["ricketts_followup.py","published_survival.R","renal_cell_sources.py",
                       "cdk46_perturbation.py","cdk46_external.py","immotion150_pfs.R",
                       "renal_followup_figures.py","verify_followup.py"]:
            launch(script)
    else:
        lockcheck()
    print("Follow-up sources and analysis protocols verified.")

