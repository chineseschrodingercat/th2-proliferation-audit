"""Fetch original public inputs for the three-cohort extension; refuse a changed snapshot."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import time
from pathlib import Path

import pandas as pd
import requests

from definitions import ROOT, RAW

URLS = {}
for acc,files in {
    "GSE176078":["suppl/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz","suppl/GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt.gz"],
    "GSE96058":["matrix/GSE96058-GPL11154_series_matrix.txt.gz","matrix/GSE96058-GPL18573_series_matrix.txt.gz",
                "suppl/GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz"]}.items():
    for f in files:
        URLS[f"{acc}/{f.split('/')[-1]}"]=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/{f}"

springer="https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2F"
URLS["GSE176078/Wu_supp_tables.xlsx"]=springer+"s41588-021-00911-1/MediaObjects/41588_2021_911_MOESM4_ESM.xlsx"
sen={
    "kirc2013_clinical.xlsx":"https://api.gdc.cancer.gov/data/5a33aa1e-f2cf-4b5a-b531-a92a3f668821",
    "kirc2013_somatic.maf.gz":"https://api.gdc.cancer.gov/data/8b57c553-552e-4020-8d30-15666f17a9bf",
    "TCGA_CDR.xlsx":"https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81",
    "absolute.tsv":"https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5",
    "GPL13497_platform.soft":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13497&targ=self&form=text&view=full",
    "Sato_array_design.tsv":"https://ftp.ebi.ac.uk/biostudies/fire/A-MEXP-/183/A-MEXP-2183/Files/A-MEXP-2183.adf.txt",
}
for release in ["HiSeqV2","HiSeqV2_PANCAN"]:
    sen["KIRC_"+release+".gz"]="https://tcga.xenahubs.net/download/TCGA.KIRC.sampleMap/"+release+".gz"
gdac="https://gdac.broadinstitute.org/runs/stddata__2015_02_04/data/KIRC/20150204/gdac.broadinstitute.org_KIRC."
for name,archive in [("KIRC_RSEM_20150204","Merge_rnaseqv2__illuminahiseq_rnaseqv2__unc_edu__Level_3__RSEM_genes_normalized__data.Level_3.2015020400.0.0.tar.gz"),
                     ("KIRC_20150204_mafs","Mutation_Packager_Calls.Level_3.2015020400.0.0.tar.gz")]:
    sen[name+".tar.gz"]=gdac+archive
    sen[name+".md5"]=gdac+archive+".md5"
for name,f in [("Sato_sdrf.tsv","E-MTAB-1980.sdrf.txt"),("Sato_expr.tsv","ccRCC_exp_log_quantile_normalized.txt"),
               ("Sato-Agilent-source.txt","ccRCC-1-tumor_expression.txt")]:
    sen[name]="https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/980/E-MTAB-1980/Files/"+f
for name,idx in [("Sato2013_Table1.xlsx",35),("Sato2013_SourceFig1.xlsx",32)]:
    sen[name]=springer+f"ng.2699/MediaObjects/41588_2013_BFng2699_MOESM{idx}_ESM.xlsx"
for typ in ["patient","sample"]:
    sen[f"Sato_clin_{typ}.tsv"]="https://media.githubusercontent.com/media/cBioPortal/datahub/1c0b70bee05792bc4714e51c16679aba3d24a8a5/public/ccrcc_utokyo_2013/data_clinical_"+typ+".txt"
URLS.update({"Sen2016/"+k:u for k,u in sen.items()})
URLS["Literature/Senbabaoglu2016/GSVA_RELEASE_3_3_gsva.R"]="https://raw.githubusercontent.com/bioc/GSVA/dd160c2b4dc068d97943cb94dfbaab528e683873/R/gsva.R"
URLS["Literature/Senbabaoglu2016/13059_2016_1092_Fig3_HTML.jpg"]="https://pmc-oa-opendata.s3.amazonaws.com/PMC5114739.1/13059_2016_1092_Fig3_HTML.jpg"


def get_file(item):
    name,url=item
    p=(ROOT if name.startswith("Literature/") else RAW)/name
    p.parent.mkdir(exist_ok=True,parents=True)
    if not p.is_file():
        for attempt in range(3):
            part=p.with_name(p.name+".part")
            try:
                with requests.get(url,stream=True,timeout=(20,120)) as r:
                    r.raise_for_status()
                    with part.open("wb") as f:
                        for block in r.iter_content(2**20):
                            f.write(block)
                    if r.headers.get("Content-Length") and not r.headers.get("Content-Encoding"):
                        assert part.stat().st_size==int(r.headers["Content-Length"])
                    with part.open("rb") as f:
                        head=f.read(30); assert b"<html" not in head.lower()
                        if name.endswith(".gz"): assert head[:2]==b"\x1f\x8b"
                part.replace(p)
                break
            except (requests.RequestException,AssertionError):
                if attempt==2: raise
                time.sleep(2)
    with p.open("rb") as f: sha=hashlib.file_digest(f,"sha256").hexdigest()
    print(name,p.stat().st_size,flush=True)
    return (p.relative_to(ROOT).as_posix(),url,p.stat().st_size,sha)


if __name__=="__main__":
    with ThreadPoolExecutor(6) as pool: rows=list(pool.map(get_file,sorted(URLS.items())))
    m=ROOT/"Data/three_cohort_source_manifest.tsv"
    d=pd.DataFrame(rows,columns=["path","source_url","bytes","sha256"])
    if m.exists():
        previous=pd.read_csv(m,sep="\t").set_index("path")
        for row in d.itertuples():
            if row.path in previous.index: assert previous.at[row.path,"sha256"]==row.sha256
    d.to_csv(m,sep="\t",index=False)

