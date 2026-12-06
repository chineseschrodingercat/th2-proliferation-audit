"""Build Manuscript/Supplementary_Software_1.zip, the reviewer-facing code archive."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

ROOT = Path(__file__).resolve().parents[2]
WORK = Path(__file__).resolve().parent
OUT = ROOT / "Manuscript" / "Supplementary_Software_1.zip"

README = """# Supplementary Software 1

Code and reproducibility records for "A widely used T helper 2 signature tracks cancer cell proliferation
in tumour transcriptomes" (Minhao Liu, Department of Chemistry and Biochemistry, Texas Tech University).

Public GitHub repository (release v1.0.0): https://github.com/chineseschrodingercat/th2-proliferation-audit

## Contents

- `Source code/` - Python and R analysis code. Entry points, run from the project root:
  - `run.py` - signature provenance, renal cohorts and unified TCGA renal models (`--check`, `--fetch`)
  - `run_followup.py` - Ricketts et al. reconstruction, random controls, renal single-cell sources, IMmotion150, cell-line experiments
  - `run_three_cohorts.py` - matched breast bulk and single-cell, Şenbabaoğlu et al. and SATO, SCAN-B
  - `run_round04.py` - pan-cancer TCGA correlations and survival, DepMap, four-cohort single-cell sources, perturbations
  - `run_round05.py --replay` - genome-wide correlation profiles and the four-family signature comparison
  - `run_round06.py --replay` - ten-cohort source and tracking analysis and the reference-state analysis
  The runners verify inputs against the manifests (`--check` verifies inputs only); the `--replay` option of rounds 5 and 6
  recomputes the tables and compares them file by file with the stored outputs.
- `Data/` - input manifests with download locations and SHA-256 checksums for every raw file.
- `Protocol/` - frozen analysis locks (JSON) recording the prespecified rules and the input hashes fixed before outcomes were computed.
- `Results/` - verification records (`verification.json`) and replay receipts (`replay_receipt.json`) for each analysis round.
- `manuscript_build/` - scripts that render the figures and Source Data from the frozen outputs and assemble the submission files.

Raw data are not redistributed; all are public and are listed in the manuscript, Supplementary Tables 2 and 3 and the manifests.

## Environment

Analyses: Python 3.13.5 (NumPy 2.4.3, pandas 2.3.3, SciPy 1.16.3, statsmodels 0.14.4, GSEApy 1.3.2, openpyxl 3.1.5,
requests 2.32.5), R 4.6.2 (survival 3.8.12), Poppler pdftotext 24.09.0; Bioconductor 3.3 GSVA for the historical
reconstruction. Figure and document assembly: matplotlib 3.10, pandas, python-docx, pandoc and LibreOffice.
"""


def add(zf, path, arc):
    zf.write(path, arc)
    return 1


with ZipFile(OUT, "w", compression=ZIP_DEFLATED) as zf:
    n = 0
    for p in sorted((ROOT / "Source code").rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts:
            n += add(zf, p, Path("Source code") / p.relative_to(ROOT / "Source code"))
    for p in sorted((ROOT / "Data").glob("*manifest*.tsv")):
        n += add(zf, p, Path("Data") / p.name)
    for p in sorted((ROOT / "Protocol").glob("*.json")):
        n += add(zf, p, Path("Protocol") / p.name)
    for name in ("verification.json", "replay_receipt.json"):
        for p in sorted((ROOT / "Results").rglob(name)):
            if "_writing07_work" not in p.parts:
                n += add(zf, p, p.relative_to(ROOT))
    for name in ("render_main_figures.py", "build_manuscript.py", "validate_package.py",
                 "package_supplementary_data.py", "package_supplementary_software.py",
                 "verified_references.tsv", "S09_Manuscript_source.md", "S09_Supplementary_source.md"):
        n += add(zf, WORK / name, Path("manuscript_build") / name)
    zf.writestr("README.md", README)
print(f"{OUT.name}: {n} files")
