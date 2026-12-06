"""Prepare lineage-unsorted primary prostate cancer cells from Apostolov et al."""
import json
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
import requests
from r06_inputs import ROOT,WORK
from r06_acquire_gbm import field
from run import digest

RAW=ROOT/"Data/raw/R06/PRAD"
OUT=WORK/"input/PRAD"
ASSET="https://datasets.cellxgene.cziscience.com/68b23fda-7191-46a5-8870-819feca3e66e.h5ad"
DATASET_ID="881e0e6b-a185-45f1-9b56-81606e91e7ff"
PAPER="https://doi.org/10.1158/0008-5472.CAN-25-1202"
PREPRINT="https://doi.org/10.1101/2024.10.23.619925"
MAJOR={"B-cells":"BP","Plasma_cells":"BP","T-cells":"TNK","Myeloid":"MY","CAFs":"SV","Endothelial":"SV","SMCs":"SV","PNS_glial":"OTHER","Unassigned":"OTHER","Epithelial":"OTHER"}
CYCLING={"Cycling_T-cells":"TNK","Cycling_Myeloid":"MY","Cycling_Epi_Basal":"OTHER","Cycling_Epi_Club":"OTHER","Cycling_Epi_Luminal":"OTHER"}

def download():
    RAW.mkdir(parents=True,exist_ok=True)
    path=RAW/"atlas.h5ad"
    if not (RAW/"dataset.json").exists():
        collection="bdac7a53-fe34-4f04-8c46-f9bd5297c099"
        url=f"https://api.cellxgene.cziscience.com/curation/v1/collections/{collection}/datasets/{DATASET_ID}"
        r=requests.get(url,timeout=40);r.raise_for_status()
        (RAW/"dataset.json").write_text(json.dumps(r.json(),indent=2),encoding="utf8")
    rec=json.loads((RAW/"dataset.json").read_text(encoding="utf8"))
    assert rec["dataset_id"]==DATASET_ID and rec["assets"][0]["url"]==ASSET
    if not path.is_file() or path.stat().st_size!=rec["assets"][0]["filesize"]:
        tmp=path.with_suffix(".partial")
        with requests.get(ASSET,stream=True,timeout=(15,150)) as r,tmp.open("wb") as out:
            r.raise_for_status()
            for b in r.iter_content(2**20):out.write(b)
        assert tmp.stat().st_size==rec["assets"][0]["filesize"]
        tmp.replace(path)
    return path

def classify(major,minor,mal):
    if mal=="malignant":
        assert major=="Epithelial"
        return "MAL"
    assert mal in {"normal","altered_benign","not_applicable"}
    if minor=="Mast_cells":return "GR"
    if major=="Cycling":return CYCLING[minor]
    return MAJOR[major]

def build():
    path=download();OUT.mkdir(parents=True,exist_ok=True)
    with h5py.File(path) as h:
        obs=h["obs"]; keys=["donor_id","sample","type","pt_cancer","ISUP_core","malignant_anno_merged",
            "celltype_major_v2","celltype_minor_v2","suspension_type","nCount_RNA"]
        m=pd.DataFrame({k:field(obs,k) for k in keys},index=field(obs,obs.attrs["_index"]))
        m.index.name="cell";assert m.index.is_unique and set(m.suspension_type)=={"cell"}
        keep=(m.type.eq("cancer") & (m.pt_cancer.astype(float)>0) & (m.ISUP_core.astype(float)>0)).to_numpy()
        assert np.array_equal(keep,m.type.eq("cancer")) and len(m)==68322
        m["selected"]=keep;flow=["donor_id","sample","type","pt_cancer","ISUP_core","selected"]
        m.groupby(flow,observed=True,dropna=False).size().rename("cells").to_csv(OUT/"sample_flow.tsv",sep="\t")
        m=m[keep].copy();assert len(m)==39755 and m.donor_id.nunique()==24 and m["sample"].nunique()==31
        m["label"]=m.celltype_minor_v2.astype(str)+" | "+m.malignant_anno_merged.astype(str)
        m["group"]=[classify(a,b,c) for a,b,c in zip(m.celltype_major_v2,m.celltype_minor_v2,m.malignant_anno_merged)]
        md=m.rename(columns={"donor_id":"patient"}).reset_index()
        md[["cell","patient","label","group","sample"]].to_csv(OUT/"cells.tsv",sep="\t",index=False)
        m.groupby(["celltype_major_v2","celltype_minor_v2","malignant_anno_merged","label","group"],observed=True,dropna=False).size().rename("cells").to_csv(OUT/"label_map.tsv",sep="\t")
        var=h["raw/var"]; feat=pd.DataFrame({"gene":field(var,"feature_name"),"ensembl":field(var,var.attrs["_index"]),"author_gene_name":field(var,"gene_name")})
        assert len(feat)==32397 and feat.ensembl.is_unique
        feat.to_csv(OUT/"genes.tsv",sep="\t",index=False)
        x=h["raw/X"];assert x.attrs["encoding-type"]=="csr_matrix"
        ptr=x["indptr"][:].astype(np.int64); ix=np.flatnonzero(keep); nnz=np.diff(ptr)[ix]; total=int(nnz.sum())
        counts=np.empty(total,np.int32); indices=np.empty(total,np.int32); pos=0
        # Read contiguous blocks from the original cell axis, subselect within each block.
        for i in range(0,len(keep),1024):
            end=min(len(keep),i+1024);a,b=ptr[i],ptr[end]
            val=x["data"][a:b]
            if not np.isfinite(val).all() or (val<0).any() or not np.array_equal(val,val.astype(np.int32)):raise ValueError("Noninteger raw UMI")
            sub=sparse.csr_matrix((val.astype(np.int32),x["indices"][a:b],ptr[i:end+1]-a),shape=(end-i,len(feat)))[keep[i:end]]
            n=sub.nnz;counts[pos:pos+n]=sub.data;indices[pos:pos+n]=sub.indices;pos+=n
        assert pos==total
        matrix=sparse.csc_matrix((counts,indices,np.r_[0,np.cumsum(nnz)]),shape=(len(feat),len(md)))
        depth=np.asarray(matrix.sum(0)).ravel().astype(np.int64); assert depth.min()>0
        ref=m.nCount_RNA.astype(np.int64).to_numpy(); gap=ref-depth
        pd.DataFrame({"patient":md.patient,"cell":md.cell,"raw_X_UMI":depth,"author_nCount_RNA":ref,"difference":gap}).to_csv(OUT/"library_audit.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
        sparse.save_npz(OUT/"matrix.npz",matrix)
    pd.crosstab(md.patient,md.group).to_csv(OUT/"patient_lineage_counts.tsv",sep="\t")
    rec={"study_doi":PAPER,"author_methods_preprint":PREPRINT,"EGA":"EGAS00001008332","versioned_asset":ASSET,
     "source_sha256":digest(path),"raw_matrix":"/raw/X; all 32,397 features supplied by CELLxGENE; author nCount_RNA retained separately",
     "selection":"whole cells; type=cancer; pt_cancer>0; ISUP_core>0. Multiplexed samples demultiplexed by genotype. Pool same-patient cancer cores.",
     "suspension":"Unfractionated tissue dissociation and filtration. Conditional Annexin-V dead-cell depletion, no lineage-specific enrichment.",
     "malignant_call":"Only author malignant_anno_merged=malignant. All other epithelial cells, including altered_benign, and cycling epithelial cells without an author malignant call retained as OTHER.",
     "n_input":len(keep),"n_selected":len(md),"patients":md.patient.nunique(),"tumor_cores":md['sample'].nunique(),
     "source_raw_UMI":int(depth.sum()),"author_nCount_RNA":int(ref.sum()),"min_difference":int(gap.min()),"max_difference":int(gap.max()),
     "lineages":md.group.value_counts().to_dict(),"derived_sha256":{p.name:digest(p) for p in OUT.glob("*") if p.is_file() and p.name!="receipt.json"}}
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n",encoding="utf8")
    print(json.dumps({k:rec[k] for k in ["n_selected","patients","source_raw_UMI","author_nCount_RNA","lineages"]}),flush=True)

if __name__=="__main__":build()
