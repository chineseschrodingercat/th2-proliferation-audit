"""Reproduce the first renal audit. Existing source files always require exact checksums."""
import argparse
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from tempfile import NamedTemporaryFile

import requests

ROOT = Path(__file__).resolve().parents[1]
CODE = Path(__file__).resolve().parent


def digest(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def inputs(fetch, manifest="source_manifest.tsv"):
    with (ROOT / "Data" / manifest).open(encoding="utf-8") as src:
        for row in csv.DictReader(src, delimiter="\t"):
            path = ROOT / row["path"]
            if not path.exists() and fetch:
                path.parent.mkdir(exist_ok=True, parents=True)
                with NamedTemporaryFile(dir=path.parent, delete=False, suffix=".part") as temp:
                    part = Path(temp.name)
                try:
                    with requests.get(row["source_url"], stream=True, timeout=(15,90)) as response:
                        response.raise_for_status()
                        with part.open("wb") as dest:
                            for chunk in response.iter_content(1024*1024):
                                dest.write(chunk)
                    if digest(part) != row["sha256"]:
                        raise ValueError(f"Upstream version changed: {path}")
                    part.replace(path)
                finally:
                    part.unlink(missing_ok=True)
            if not path.exists() or digest(path) != row["sha256"]:
                raise ValueError(f"Missing or changed source: {path}")


def lockcheck(skip_derived=False):
    record = json.loads((ROOT / "Protocol/renal_preoutcome_lock.json").read_bytes())
    for name, value in record["sha256"].items():
        if skip_derived and name.startswith("Data/derived/"):
            continue
        path = ROOT / name
        if name == "Protocol/S09_立项书_v1.1.md" and not path.exists():
            path = ROOT / "Archive" / path.name
        if digest(path) != value:
            raise ValueError(f"Pre-outcome checksum mismatch: {name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch",action="store_true",help="retrieve missing original files from their recorded URLs")
    parser.add_argument("--check",action="store_true",help="verify sources and locked definitions without fitting models")
    args = parser.parse_args()
    inputs(args.fetch)
    lockcheck(skip_derived=not args.check)
    if not args.check:
        for step in ["definitions.py","renal_scores.py","renal_survival.R","renal_diagnostics.R",
                     "ricketts_cohort.py","verify_analysis.py"]:
            command = [sys.executable,"-B","-X","utf8"] if step.endswith(".py") else ["Rscript","--vanilla"]
            subprocess.run([*command, str(CODE / step)],cwd=ROOT, check=True)
            if step == "definitions.py":
                lockcheck()
    print("Source files and pre-outcome checksums verified.")
