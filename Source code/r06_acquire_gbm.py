"""Fetch the versioned author atlas and select primary, unsorted whole-cell GBM cores."""
import json,time
from concurrent.futures import ThreadPoolExecutor
import h5py
import numpy as np
import pandas as pd
import requests
from scipy import sparse
from r06_inputs import ROOT,WORK
from run import digest

BASE=ROOT/"Data/raw/R06/GBM"
DEST=WORK/"input/GBM"
GROUP={"Malignant":"MAL","B cells":"BP","T cells":"TNK","NK cells":"TNK","Dendritic cells":"MY","Myeloid":"MY",
       "Mast cells":"GR","Endothelial cells":"SV","VLMCs":"SV","Epithelial cells":"OTHER","Erythrocytes":"OTHER",
       "GABAergic neurons":"OTHER","Glutamatergic neurons":"OTHER","Keratinocytes":"OTHER","Oligodendrocytes":"OTHER"}
SELECT={"Primary_or_Recurrent":"Primary","IDH_status":"wild_type","tumour_abbreviated":"GBM","suspension_type":"cell","FACS_sorting":"FALSE","Tumour_Margin":"Core"}

def download():
    record=json.loads((BASE/"dataset.json").read_bytes());a=record["assets"][0];out=BASE/"atlas.h5ad";tmp=BASE/"atlas.h5ad.part"
    if out.is_file() and out.stat().st_size==a["filesize"]:return out
    n=a["filesize"];step=32*1024**2
    with tmp.open("wb") as f:f.truncate(n)
    def fetch(start):
        end=min(n,start+step)-1
        for attempt in range(4):
            try:
                with requests.get(a["url"],params={"slice":start},headers={"Range":f"bytes={start}-{end}"},timeout=(15,90),stream=True) as response:
                    response.raise_for_status()
                    if response.headers.get("Content-Range")!=f"bytes {start}-{end}/{n}":raise IOError("HTTP range mismatch")
                    with tmp.open("r+b") as f:
                        f.seek(start);written=0
                        for chunk in response.iter_content(2**20):
                            written+=len(chunk)
                            if written>end-start+1:raise IOError("Overlong chunk")
                            f.write(chunk)
                        if written!=end-start+1:raise IOError("Truncated range")
                return
            except (requests.RequestException,OSError):
                if attempt==3:raise
                time.sleep(2**attempt)
    with ThreadPoolExecutor(8) as ex:list(ex.map(fetch,range(0,n,step)))
    with h5py.File(tmp) as h:assert "raw/X" in h and h["obs/donor_id/codes"].shape==(record["cell_count"],)
    tmp.replace(out);return out

def field(group,name):
    value=group[name]
    if isinstance(value,h5py.Group):
        cats=value["categories"];labels=cats.asstr()[:] if cats.dtype.kind in "OSU" else cats[:]
        return pd.Categorical.from_codes(value["codes"][:].astype(int),labels)
    return value.asstr()[:] if value.dtype.kind in "OSU" else value[:]

def build():
    path=download();DEST.mkdir(exist_ok=True,parents=True)
    with h5py.File(path) as h:
        obs=h["obs"];cols=[*SELECT,"donor_id","orig.ident","Author_Cell_Type","prior_treatment","cell_het_paper_id"]
        m=pd.DataFrame({k:field(obs,k) for k in cols},index=field(obs,obs.attrs["_index"]))
        assert m.index.is_unique and m["donor_id"].notna().all()
        keep=np.ones(len(m),bool)
        for key,value in SELECT.items():keep &= m[key].astype(str).str.upper().eq(value.upper()).to_numpy()
        m["selected"]=keep
        flow=m.groupby(list(SELECT)+["donor_id","orig.ident","prior_treatment","selected"],observed=True,dropna=False).size()
        flow.to_csv(DEST/"sample_flow.tsv",sep="\t",header=["cells"])
        sel=m[keep];assert len(sel)==131272 and sel.donor_id.nunique()==11
        md=pd.DataFrame({"cell":sel.index,"patient":sel.donor_id.astype(str).values,"label":sel.Author_Cell_Type.astype(str).values})
        md["group"]=md.label.map(GROUP);assert md.group.notna().all()
        md.to_csv(DEST/"cells.tsv",sep="\t",index=False)
        var=h["raw/var"];names=field(var,"feature_name");ids=field(var,var.attrs["_index"])
        pd.DataFrame({"gene":names,"ensembl":ids}).to_csv(DEST/"genes.tsv",sep="\t",index=False)
        x=h["raw/X"];assert x.attrs["encoding-type"]=="csr_matrix"
        ptr=x["indptr"][:];indices=np.flatnonzero(keep);bounds=np.flatnonzero(np.diff(indices)!=1)+1
        total=int(np.diff(ptr)[indices].sum());data=np.empty(total,dtype=np.int32);idx=np.empty(total,dtype=np.int32);offset=0
        for run in np.split(indices,bounds):
            left,right=int(ptr[run[0]]),int(ptr[run[-1]+1])
            for start in range(left,right,4*1024**2):
                stop=min(start+4*1024**2,right);values=x["data"][start:stop]
                if (values<0).any() or not np.array_equal(values,values.astype(np.int32)):raise ValueError("Non-UMI raw matrix")
                count=stop-start;data[offset:offset+count]=values;idx[offset:offset+count]=x["indices"][start:stop];offset+=count
        assert offset==total
        ptr_sel=np.r_[0,np.cumsum(np.diff(ptr)[indices],dtype=np.int64)]
        mat=sparse.csc_matrix((data,idx,ptr_sel),shape=(len(ids),len(md)))
        sparse.save_npz(DEST/"matrix.npz",mat)
        depth=np.asarray(mat.sum(axis=0)).ravel();assert depth.min()>0
        pd.DataFrame({"patient":md.patient,"UMI":depth}).groupby("patient").agg(cells=("UMI","size"),UMI=("UMI","sum")).to_csv(DEST/"patient_totals.tsv",sep="\t")
    pd.Series(GROUP,name="group").rename_axis("author_label").to_csv(DEST/"label_map.tsv",sep="\t")
    urls=json.loads((BASE/"dataset.json").read_bytes())
    rec={"collection_doi":urls["collection_doi"],"source_asset":urls["assets"][0],"source_sha256":digest(path),"selection":SELECT,"treatment_note":"Five known untreated and six unknown prior treatment; all selected specimens are primary tumour cores.","derived":{p.name:digest(p) for p in sorted(DEST.glob("*")) if p.is_file() and p.name!="receipt.json"}}
    (DEST/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n",encoding="utf8")
    print("GBM",len(md),md.patient.nunique(),flush=True)
if __name__=="__main__":build()
