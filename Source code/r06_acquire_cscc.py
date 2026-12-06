"""Ji et al. whole-tumour cSCC UMI input, excluding both CD45-sorted donors."""
import gzip,json
import numpy as np
import pandas as pd
import requests
from scipy import sparse
from r06_inputs import ROOT,WORK
from run import digest
BASE=ROOT/"Data/raw/R06/cSCC";DEST=WORK/"input/cSCC"
MAPPING={"Tumor_KC_Basal":"MAL","Tumor_KC_Diff":"MAL","Tumor_KC_Cyc":"MAL","TSK":"MAL","Tcell":"TNK","NK":"TNK","B Cell":"BP","Mac":"MY","LC":"MY","PDC":"MY","CLEC9A":"MY","CD1C":"MY","ASDC":"MY","MDSC":"OIMM","Endothelial Cell":"SV","Fibroblast":"SV","Keratinocyte":"OTHER","Pilosebaceous":"OTHER","Melanocyte":"OTHER","Eccrine":"OTHER"}
GEO="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144236/suppl/"
def main():
    BASE.mkdir(exist_ok=True,parents=True);DEST.mkdir(exist_ok=True,parents=True)
    urls={f"GSE144236_{f}.txt.gz":GEO+f"GSE144236_{f}.txt.gz" for f in ["patient_metadata_new","cSCC_counts"]}
    urls["publication.xml"]="https://pmc-oa-opendata.s3.amazonaws.com/PMC7391009.1/PMC7391009.1.xml"
    for name,url in urls.items():
        if not (BASE/name).is_file():
            with requests.get(url,stream=True,timeout=(15,90)) as r,(BASE/(name+".part")).open("wb") as f:
                r.raise_for_status()
                for chunk in r.iter_content(2**20):f.write(chunk)
            (BASE/(name+".part")).replace(BASE/name)
    md=pd.read_csv(BASE/"GSE144236_patient_metadata_new.txt.gz",sep="\t")
    assert md.index.is_unique and md.patient.nunique()==10
    md["decision"]=np.select([md["tum.norm"].ne("Tumor"),md.patient.isin(["P1","P8"]),md.level1_celltype.eq("Multiplet")],["normal","CD45_separated_donor","multiplet"],default="include")
    md.groupby(["patient","tum.norm","decision"]).size().rename("cells").to_csv(DEST/"sample_flow.tsv",sep="\t")
    with gzip.open(BASE/"GSE144236_cSCC_counts.txt.gz","rt") as f:
        ids=pd.Index([s.strip('"') for s in f.readline().rstrip().split("\t")])
        assert ids.is_unique and set(ids)==set(md.index);md=md.loc[ids]
        use=md.decision.eq("include").to_numpy();sel=md[use].copy();cols=len(ids)
        genes=[];blocks=[];pending=[]
        for line in f:
            name,text=line.rstrip().split("\t",1);name=name.strip('"')
            if name in ["Patient","Tissue: 0=Normal, 1=Tumor"]:continue
            counts=np.fromstring(text,sep="\t",dtype=np.int32)
            assert len(counts)==cols and counts.min()>=0
            pending.append(counts[use]);genes.append(name)
            if len(pending)==128:
                blocks.append(sparse.csr_matrix(np.stack(pending)));pending=[]
        if pending:blocks.append(sparse.csr_matrix(np.stack(pending)))
    X=sparse.vstack(blocks,format="csr")
    lib=np.asarray(X.sum(0)).ravel()
    np.testing.assert_array_equal(lib,sel.nCount_RNA)
    sel["group"]=sel.level2_celltype.map(MAPPING);assert sel.group.notna().all() and sel.patient.nunique()==8
    sel[["patient","level2_celltype","group"]].rename(columns={"level2_celltype":"label"}).to_csv(DEST/"cells.tsv",sep="\t",index_label="cell")
    pd.DataFrame({"gene":genes}).to_csv(DEST/"genes.tsv",sep="\t",index=False)
    sparse.save_npz(DEST/"matrix.npz",X)
    sel.groupby(["level2_celltype","group"]).size().rename("cells").to_csv(DEST/"label_map.tsv",sep="\t")
    rec={"study":"Ji et al., Cell 2020, 10.1016/j.cell.2020.05.039","accession":"GSE144236","units":"raw UMI, column sum matches author nCount_RNA for every selected barcode","selection":"Primary cSCC, no lineage selection. P1 only CD45-negative and P8 split +/- fractions excluded. Viability sorting for retained donors. Author multiplets excluded. Unresolved Keratinocyte retained as OTHER. MDSC retained as OIMM.","patients":int(sel.patient.nunique()),"cells":len(sel),"UMI":int(lib.sum()),"inputs":{k:{"url":v,"sha256":digest(BASE/k)} for k,v in urls.items()},"outputs":{p.name:digest(p) for p in sorted(DEST.glob("*")) if p.is_file() and p.name!="receipt.json"}}
    (DEST/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print(rec["patients"],rec["cells"],rec["UMI"],flush=True)
if __name__=="__main__":main()
