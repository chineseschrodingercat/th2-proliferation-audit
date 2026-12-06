"""Replay the paired breast, published kidney and SCAN-B tasks from archived inputs."""
import argparse
import json
from run import CODE, ROOT, digest, inputs
from run_followup import launch

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--check",action="store_true")
parser.add_argument("--fetch",action="store_true")
args=parser.parse_args()
inputs(args.fetch,"three_cohort_source_manifest.tsv")
old=json.loads((ROOT/"Protocol/renal_preoutcome_lock.json").read_bytes())["sha256"]
for name in ["Data/raw/HGNC/hgnc_complete_set.txt","Data/derived/definitions/source_membership.tsv",
             "Data/derived/definitions/renal_panels.json","Literature/Senbabaoglu2016/MOESM2.xlsx","Source code/definitions.py"]:
    assert digest(ROOT/name)==old[name],name
lock=json.loads((ROOT/"Protocol/three_cohort_lock.json").read_bytes())
assert digest(ROOT/lock["protocol"])==lock["sha256"]
assert digest(ROOT/"Data/derived/definitions/renal_panels.json")==lock["panels_sha256"]
if not args.check:
    for stage in ["wu_paired.py","sen2016_extension.py","sen2016_survival.R","sen_endpoint_audit.py","sen_historical_gsva.R",
                  "third_diagnostics.py","scanb_extension.py","scanb_survival.R","scanb_associations.py",
                  "verify_three_cohorts.py"]:
        launch(stage)
print("Verified frozen inputs, gene definitions and three-cohort protocol.")

