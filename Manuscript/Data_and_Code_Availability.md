# Data and code availability

## Data availability

All analyses reuse published, de-identified datasets. The manuscript's Data availability section and Supplementary Tables 2 and 3 identify the public sources for every main result, and [Data_Sources.tsv](Data_Sources.tsv) records the specific release, accession or versioned asset for each input collection (TCGA PanCancer Atlas via GDC, historical Broad GDAC Firehose and UCSC Xena renal archives, DepMap 24Q4, GEO single-cell/perturbation/SCAN-B cohorts, versioned CELLxGENE glioblastoma and prostate H5AD matrices, BioStudies E-MTAB-1980, cBioPortal IMmotion150, DICE and MSigDB C7/Hallmark/GO).

[Source_Data.xlsx](Source_Data.xlsx) contains one worksheet per plotted table for Figs. 1–7 and Supplementary Fig. 1, with an `Index` sheet. The same tables are provided in [Source_Data/](Source_Data/) as tab-separated UTF-8 files. [Supplementary_Data_1.zip](Supplementary_Data_1.zip) contains the additional Cox model, score-agreement, time-varying and coverage diagnostic tables.

Within the project, the TCGA EB++ matrix and clinical endpoints use the Genomic Data Commons releases specified in `Data/r04_source_manifest.tsv`. Historical renal expression and mutation inputs use the dated Firehose releases, versioned cBioPortal inputs and author supplements specified in `Data/source_manifest.tsv`, `Data/followup_source_manifest.tsv` and `Data/three_cohort_source_manifest.tsv`. The ten-cohort single-cell release and label decisions are pinned in `Protocol/r06_cohorts_lock.json`.

## Code availability

All analysis code, input manifests with SHA-256 checksums, frozen protocol lock files, replay and verification records, figure source data, and figure- and manuscript-assembly scripts are publicly available on GitHub:

- **Repository**: <https://github.com/chineseschrodingercat/th2-proliferation-audit> (release `v1.0.0`, MIT licence)
- **Submission archive**: [Supplementary_Software_1.zip](Supplementary_Software_1.zip) (identical reviewer-facing snapshot)

Analysis entry points, run from the project root with the versioned inputs in place:

```powershell
python -B -X utf8 "Source code/run.py"
python -B -X utf8 "Source code/run_followup.py"
python -B -X utf8 "Source code/run_three_cohorts.py"
python -B -X utf8 "Source code/run_round04.py"
python -B -X utf8 "Source code/run_round05.py" --replay
python -B -X utf8 "Source code/run_round06.py" --replay
```

The archived analysis environment used Python 3.13.5 (NumPy 2.4.3, pandas 2.3.3, SciPy 1.16.3, statsmodels 0.14.4, GSEApy 1.3.2), R 4.6.2 (`survival` 3.8.12) and Bioconductor 3.3 `GSVA`. Figures and submission documents are built from the frozen outputs by `Results/_writing07_work/render_main_figures.py` and `Results/_writing07_work/build_manuscript.py` (matplotlib, pandas, python-docx, pandoc and LibreOffice).
