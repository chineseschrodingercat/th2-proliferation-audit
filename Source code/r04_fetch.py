"""Download round-four public objects with validated, atomic saves."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys,time
import requests
from definitions import RAW
BASE=RAW/"R04"
URLS={}
def geo(a,names):
    for f in names:
        sub="matrix" if "series_matrix" in f else "suppl"
        URLS[f"{a}/{f}"]=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/{sub}/{f}"
geo("GSE178341",["GSE178341_crc10x_full_c295v4_submit"+s for s in [".h5","_cluster.csv.gz","_metatables.csv.gz"]])
geo("GSE131907",["GSE131907_Lung_Cancer_cell_annotation.txt.gz","GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz","GSE131907_Lung_Cancer_Feature_Summary.xlsx"])
geo("GSE93204",["GSE93204_series_matrix.txt.gz"])
geo("GSE145316",["GSE145316_RAW.tar"])
URLS.update({"TCGA/EBPlusPlus.tsv":"https://api.gdc.cancer.gov/data/3586c0da-64d0-4b74-a449-5ff4d9136611",
    "xCell/xCell.data.rda":"https://raw.githubusercontent.com/dviraran/xCell/20e2919eefd37e15af35f29f4944e30697098a28/data/xCell.data.rda",
    "DepMap24Q4/default.csv":"https://ndownloader.figshare.com/files/51065339",
    "TCGA/Thorsson_S1.xlsx":"https://ars.els-cdn.com/content/image/1-s2.0-S1074761318301213-mmc2.xlsx",
    "GSE178341/malignancy.csv.gz":"https://portals.broadinstitute.org/crc-immune-hubs/extra/data/GSE178341_crc10x_TvsN_classifier_prediction.csv.gz",
    "DepMap24Q4/expression.csv":"https://ndownloader.figshare.com/files/51065489",
    "DepMap24Q4/model.csv":"https://ndownloader.figshare.com/files/51065297",
    "DepMap24Q4/condition.csv":"https://ndownloader.figshare.com/files/51065300",
    "DepMap24Q4/profiles.csv":"https://ndownloader.figshare.com/files/51065723",
    "xCell/signatures.xlsx":"https://media.springernature.com/full/springer-static/esm/art%3A10.1186%2Fs13059-017-1349-1/MediaObjects/13059_2017_1349_MOESM3_ESM.xlsx",
    "MSigDB/GOBP_CELL_CYCLE.json":"https://www.gsea-msigdb.org/gsea/msigdb/download_geneset.jsp?geneSetName=GOBP_CELL_CYCLE&fileType=json",
    "GSE93204/GPL6480.soft":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6480&targ=self&form=text&view=full",
    "GSE145316/GSE145316_family.soft.gz":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE145nnn/GSE145316/soft/GSE145316_family.soft.gz"})
def fetch(item):
    name,url=item;p=BASE/name
    if p.exists():return p
    p.parent.mkdir(exist_ok=True,parents=True)
    for attempt in range(3):
        try:
            tmp=p.with_name(p.name+".download")
            with requests.get(url,stream=True,timeout=(20,150)) as r:
                r.raise_for_status()
                with tmp.open("wb") as f:
                    for block in r.iter_content(2**20):f.write(block)
                if r.headers.get("Content-Length") and not r.headers.get("Content-Encoding"):
                    assert tmp.stat().st_size==int(r.headers["Content-Length"])
            with tmp.open("rb") as f:
                head=f.read(40);assert b"<html" not in head.lower()
                if name.endswith(".gz"):assert head[:2]==b"\x1f\x8b"
            tmp.replace(p);print(name,p.stat().st_size,flush=True);return p
        except (requests.RequestException,AssertionError):
            if attempt==2:raise
            time.sleep(3)
if __name__=="__main__":
    selected={k:v for k,v in URLS.items() if not sys.argv[1:] or any(k.startswith(s) for s in sys.argv[1:])}
    with ThreadPoolExecutor(6) as ex:list(ex.map(fetch,selected.items()))

