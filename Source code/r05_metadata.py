"""Prepare only input labels and patient IDs; no signature outcomes are read here."""
from pathlib import Path
import io,tarfile
import numpy as np
import pandas as pd
from r04_common import ROOT,RAW,BASE,WORK
P=ROOT/"Protocol"; R5=ROOT/"Data/derived/round05";R5.mkdir(exist_ok=True)
COHORTS=("renal","breast","CRC","LUAD")

def metadata(k):
    if k=="renal":
        b=RAW/"GSE159115"
        m=pd.concat([pd.read_csv(b/f"GSE159115_{name}_anno.csv.gz") for name in ("ccRCC","chRCC")]).set_index("cell")
        m["label"]=m.anno;m["patient"]=m.patient.astype(str)
        lookup={"Tumor":"MAL","Tcell":"TNK","Tcell_CD8":"TNK","Bcell":"BP","Plasma":"BP","Macro":"MY","Macro_MKI67":"MY","Mast":"GR","ua":"OTHER","Peri":"SV","vSMC":"SV"}
        m["group"]=m.label.map(lambda s:"SV" if s.startswith("Endo") else lookup[s])
    elif k=="breast":
        with tarfile.open(next((RAW/"GSE176078").glob("*.tar.gz"))) as tar:
            m=pd.read_csv(io.BytesIO(tar.extractfile(next(t for t in tar if t.name.endswith("metadata.csv"))).read()),index_col=0)
        m["label"]=m.celltype_major+"|"+m.celltype_minor;m["patient"]=m["orig.ident"].astype(str)
        m["group"]=m.celltype_major.map({"T-cells":"TNK","B-cells":"BP","Plasmablasts":"BP","CAFs":"SV","PVL":"SV","Endothelial":"SV","Myeloid":"MY","Normal Epithelial":"OTHER","Cancer Epithelial":"MAL"})
    elif k=="CRC":
        b=BASE/"GSE178341"
        m=pd.read_csv(next(b.glob("*metatables*"))).set_index("cellID").query("SPECIMEN_TYPE=='T' and PROCESSING_TYPE=='unsorted'")
        m=m.join(pd.read_csv(next(b.glob("*cluster*"))).set_index("sampleID"))
        pred=pd.read_csv(b/"malignancy.csv.gz",sep="\t").set_index("sampleID").isT
        m["patient"]=m.PID.astype(str);m["label"]=m.clMidwayPr.copy()
        epi=m.label.eq("Epi");assert pred.reindex(m.index[epi]).notna().all()
        m.loc[epi&(pred.reindex(m.index)==1),"label"]="Epi_isT"
        groups={"TNK":"TCD4 TCD8 Tgd TZBTB16 NK","BP":"B Plasma","MY":"DC Macro Mono","GR":"Mast Granulo","SV":"Endo Fibro Peri SmoothMuscle","OIMM":"ILC","MAL":"Epi_isT","OTHER":"Epi Schwann"}
        m["group"]=m.label.map({v:k for k,vs in groups.items() for v in vs.split()})
    else:
        m=pd.read_csv(next((BASE/"GSE131907").glob("*annotation*")),sep="\t").query("Sample_Origin=='tLung'").set_index("Index")
        old=pd.read_csv(WORK/"sc/lung_cells.tsv",sep="\t").set_index("Index")
        m["patient"]=old.patient;m["label"]=m.Cell_type
        m.loc[old.mal,"label"]="Epithelial cells_tumor"
        m["group"]=m.label.map({"T lymphocytes":"TNK","NK cells":"TNK","B lymphocytes":"BP","Myeloid cells":"MY","MAST cells":"GR","Epithelial cells_tumor":"MAL","Endothelial cells":"SV","Fibroblasts":"SV","Epithelial cells":"OTHER"})
    assert m.index.is_unique and m[["group","patient","label"]].notna().all().all(), k
    return m

def target(name):
    s=name.split("%")[0].lower()
    if s in {"clp","cmp","gmp","mdsc"}:return "NR"
    if any(x in s for x in ["b cell","b-cell"," b cell","plasma"]):return "BP"
    if s in {"dc","adc","idc","cdc","pdc"} or any(x in s for x in ["mono","macroph","dendrit"]):return "MY"
    if any(x in s for x in ["eosino","neutro","mast","basoph"]):return "GR"
    if any(x in s for x in [" t","t ","th","treg","tfh","tg","tcm","tem","nk","killer","cytotoxic","t-cell"]):return "TNK"
    raise ValueError(name)

def main():
    info=pd.read_csv(ROOT/"Results/round04/T3/signature_metrics.tsv",sep="\t",usecols=["signature","family","source_name","identity_signature"])
    d=info[info.identity_signature].copy();d["cell_type"]=d.source_name.str.split("%").str[0];d["target"]=d.source_name.map(target)
    d.to_csv(P/"r05_signature_targets.tsv",sep="\t",index=False)
    labels=[]
    for k in COHORTS:
        m=metadata(k);labels.append(m[["label","group"]].drop_duplicates().sort_values("label").assign(cohort=k))
    pd.concat(labels).to_csv(P/"r05_cell_labels.tsv",sep="\t",index=False)
if __name__=="__main__":main()
