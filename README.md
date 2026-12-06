# Th2 Signature Proliferation Audit

Reproducible analysis code, SHA-256 input manifests, frozen protocol lock files, verification/replay receipts, figure source data and build scripts for:

> **A widely used T helper 2 signature tracks cancer cell proliferation in tumour transcriptomes**
> Minhao Liu — Department of Chemistry and Biochemistry, Texas Tech University (<minhliu@ttu.edu>)

## Overview

This repository audits the widely reused 26-gene Bindea et al. T helper 2 (Th2) bulk transcriptome signature across:
- **33 TCGA cancer types** (9,849 patients) and **1,319 immune-free solid-tumour cancer cell lines** (DepMap 24Q4)
- **10 primary tumour single-cell RNA-seq cohorts** (202 patients, 611,017 cells), separating cellular transcript origin from between-patient tracking, with 20%/50% malignant-cell downsampling checks and **24 paired bulk/single-cell breast tumours**
- **4 CDK4/6 inhibitor breast cancer cell-line studies** across three independent laboratories (including two isogenic *RB1*-knockout comparisons) and **paired patient biopsies** from NeoPalAna
- **Historical renal reconstructions** (Ricketts et al., *n* = 839; Şenbabaoğlu et al., *n* = 529/415, Bioconductor 3.3 GSVA replay), **TCGA pan-cancer paired Cox meta-analysis** (22 fitted cancer types; 1,000 random 8-gene deletions & expression-matched 18-gene controls), and external cohorts (**SATO**, **SCAN-B** *n* = 3,073 with 136 technical replicate pairs, **IMmotion150**)
- **Genome-wide gene–score correlation profiles** across 33 TCGA cancer types and a **364-signature cross-collection audit** (Bindea, Charoentong, PanImmune, xCell) plus DICE and MSigDB C7 reference-state evaluations

## Repository Layout

| Path | Contents |
|---|---|
| `Source code/` | Python and R analysis scripts and entry points (`run*.py`), plus original reference audit scripts (`reference_scripts/`). |
| `Data/` | Input manifests (`*manifest*.tsv`) listing exact public URLs, accessions and SHA-256 checksums for every raw dataset (raw data are not redistributed). |
| `Protocol/` | Pre-outcome frozen JSON protocol lock files (`*.json`) and reference mapping/endpoint tables (`*.tsv`). |
| `Results/` | Independent verification records (`verification.json`) and end-to-end replay receipts (`replay_receipt.json`) for every analysis round. |
| `Manuscript/Source_Data/` | All 33 plotted source-data tables underlying Figures 1–7 and Supplementary Figure 1, plus `Data_Sources.tsv` and `Data_and_Code_Availability.md`. |
| `manuscript_build/` | Scripts for rendering publication figures (`render_main_figures.py`), assembling documents (`build_manuscript.py`), packaging archives and running automated validation (`validate_package.py`). |

## Reproducing the Analyses

All primary datasets are public and documented in `Manuscript/Data_Sources.tsv` and `Data/*manifest*.tsv`. With the versioned inputs retrieved into `Data/raw/` (using `--fetch` where supported), run the pipeline from the project root:

```bash
python -B -X utf8 "Source code/run.py"
python -B -X utf8 "Source code/run_followup.py"
python -B -X utf8 "Source code/run_three_cohorts.py"
python -B -X utf8 "Source code/run_round04.py"
python -B -X utf8 "Source code/run_round05.py" --replay
python -B -X utf8 "Source code/run_round06.py" --replay
```

Use `--check` on rounds 1–5 to verify checksums and protocol locks without recomputing.

## Computational Environment

- **Python 3.13.5**: `NumPy` 2.4.3, `pandas` 2.3.3, `SciPy` 1.16.3, `statsmodels` 0.14.4, `GSEApy` 1.3.2, `openpyxl` 3.1.5, `requests` 2.32.5
- **R 4.6.2**: `survival` 3.8.12 (plus Bioconductor 3.3 `GSVA` for the historical Şenbabaoğlu et al. score replay)
- **Utilities & figure/document assembly**: Poppler `pdftotext` 24.09.0, `matplotlib` 3.10, `python-docx`, `PyMuPDF`, `Pillow`, `pandoc`, LibreOffice

## License

MIT License (see `LICENSE`). All reused third-party public datasets retain their respective original licences and citations.
