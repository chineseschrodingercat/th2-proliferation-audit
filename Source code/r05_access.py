"""Record public reference availability without computing any held-out outcomes."""
import hashlib,io,zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests,pandas as pd
from openpyxl import load_workbook
from r05_metadata import ROOT
out=ROOT/"Data/raw/R05/reference_access";out.mkdir(exist_ok=True,parents=True)
links={"LM22_NIHMS.xlsx":"https://pmc.ncbi.nlm.nih.gov/articles/instance/4739640/bin/NIHMS670442-supplement-2.xlsx",
"LM22_OA.xlsx":"https://pmc-oa-opendata.s3.amazonaws.com/PMC4739640.1/NIHMS670442-supplement-2.xlsx",
"LM22_metadata.xlsx":"https://pmc-oa-opendata.s3.amazonaws.com/PMC4739640.1/NIHMS670442-supplement-3.xlsx",
"LM22_publisher.xlsx":"https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fnmeth.3337/MediaObjects/41592_2015_BFnmeth3337_MOESM2_ESM.xlsx",
"MCPcounter_genes.txt":"https://raw.githubusercontent.com/ebecht/MCPcounter/master/Signatures/genes.txt",
"C7_ImmuneSigDB.gmt":"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/c7.immunesigdb.v2025.1.Hs.symbols.gmt",
"DICE_downloads.html":"https://dice-database.org/downloads"}
for n in ["CD4_NAIVE","CD4_STIM","CD8_NAIVE","CD8_STIM","mean_tpm_merged"]:links["DICE_"+n+".csv"]="https://dice-database.org/download/"+n+("_TPM" if n!="mean_tpm_merged" else "")+".csv"
def fetch(item):
    name,url=item
    try:
        r=requests.get(url,timeout=45);raw=r.content;msg=""
        if name.endswith(".xlsx"):
            valid=zipfile.is_zipfile(io.BytesIO(raw))
            if valid:msg=str(load_workbook(io.BytesIO(raw),read_only=True).sheetnames)[:180]
        elif name.endswith(".csv"):
            head=raw[:300].decode(errors="replace");valid="," in head and "<html" not in head.lower() and len(raw)>100000;msg=head.splitlines()[0][:80]
        elif name.endswith(".gmt"):valid=all(len(line.split(b"\t"))>2 for line in raw.splitlines()) and len(raw.splitlines())>100;msg="GMT, whole file"
        elif name.endswith(".html"):valid=b"CD4_STIM_TPM.csv" in raw;msg="public link catalogue"
        else:valid=b"Cell population" in raw[:150];msg="marker-table header"
        valid=valid and r.ok
        if valid:(out/name).write_bytes(raw)
        return name,url,r.status_code,valid,len(raw),hashlib.sha256(raw).hexdigest() if valid else "",msg
    except Exception as e:return name,url,0,False,0,"",str(e)
if __name__=="__main__":
    table=pd.DataFrame(list(ThreadPoolExecutor(5).map(fetch,links.items())),columns="file url http usable bytes sha256 structure".split())
    table.to_csv(ROOT/"Protocol/r05_P2_access.tsv",sep="\t",index=False);print(table[["file","http","usable","bytes","structure"]].to_string(index=False))
