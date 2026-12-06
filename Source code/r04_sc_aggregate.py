"""Aggregate author-annotated cells within patients. CRC is streamed by CSC columns."""
import gzip,io,tarfile,zipfile,re,sys
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from r04_common import *

D=OUT/"T4";D.mkdir(exist_ok=True)
cache=WORK/"sc";cache.mkdir(exist_ok=True)
groups=["all","mal","T","CD4"]

def symbols(names,ens=None):
    gm=GeneMap()
    if ens is None:return [gm.resolve(g)[0] for g in names]
    h=pd.read_csv(RAW/"HGNC/hgnc_complete_set.txt",sep="\t",dtype=str).fillna("")
    h=h[h.ensembl_gene_id.ne("")&h.status.eq("Approved")]
    lookup=dict(zip(h.loc[~h.ensembl_gene_id.duplicated(False),"ensembl_gene_id"],h.loc[~h.ensembl_gene_id.duplicated(False),"symbol"]))
    return [lookup[e.split(".")[0]] if e.split(".")[0] in lookup else gm.resolve(g)[0] for g,e in zip(names,ens)]

def group_design(md):
    names=sorted(md.patient.unique());loc={p:i for i,p in enumerate(names)}
    pat=md.patient.map(loc).to_numpy()
    rr=[];cc=[]
    for i,key in enumerate(groups):
        ix=np.flatnonzero(np.ones(len(md),bool) if key=="all" else md[key].eq(True).to_numpy())
        rr.extend(ix);cc.extend(i*len(names)+pat[ix])
    G=sparse.csr_matrix((np.ones(len(rr),dtype=float),(rr,cc)),shape=(len(md),len(names)*4))
    meta=md.groupby("patient").agg(cells=("mal","size"),malignant=("mal","sum"),T=("T","sum"),CD4=("CD4","sum"),
                                    cycling=("cycling","sum")).loc[names]
    return names,G,meta

def save(name,features,counts,patients,meta,has_cd4=True,has_cycle=True):
    meta=meta.copy();meta["CD4_available"]=has_cd4;meta["cycling_available"]=has_cycle
    for i,g in enumerate(groups):
        sub=counts[:,i*len(patients):(i+1)*len(patients)]
        meta.loc[patients,g+"_library_UMI"]=sub.sum(axis=0)
        d=pd.DataFrame(sub,index=features,columns=patients)
        d=d[d.index!=""].groupby(level=0,sort=True).sum()
        d.to_csv(cache/f"{name}_{g}.tsv.gz",sep="\t",index_label="gene",compression={"method":"gzip","mtime":0})
    meta.to_csv(D/(name+"_patient_qc.tsv"),sep="\t",index_label="patient")

def wu():
    with tarfile.open(next((RAW/"GSE176078").glob("*.tar.gz"))) as t:
        lookup={Path(m.name).name:m for m in t if m.isfile()}
        def tab(n,**kw):return pd.read_csv(io.BytesIO(t.extractfile(lookup[n]).read()),**kw)
        md=tab("metadata.csv",index_col=0);bc=tab("count_matrix_barcodes.tsv",header=None)[0]
        md=md.loc[bc].copy();gn=tab("count_matrix_genes.tsv",header=None)[0];X=mmread(t.extractfile(lookup["count_matrix_sparse.mtx"])).tocsr()
    md["patient"]=md["orig.ident"];md["mal"]=md.celltype_major=="Cancer Epithelial"
    md["T"]=md.celltype_minor.isin(["Cycling T-cells","T cells CD4+","T cells CD8+"])
    md["CD4"]=md.celltype_minor.eq("T cells CD4+");md["cycling"]=md.celltype_minor.eq("Cancer Cycling")
    assert np.array_equal(np.asarray(X.sum(axis=0)).ravel(),md.nCount_RNA)
    pts,G,meta=group_design(md)
    save("breast",symbols(gn),(X@G).toarray(),pts,meta)

def renal():
    b=RAW/"GSE159115";md=pd.concat([pd.read_csv(b/f"GSE159115_{x}_anno.csv.gz") for x in ["ccRCC","chRCC"]]).set_index("cell",verify_integrity=True)
    md["mal"]=md.anno.eq("Tumor");md["T"]=md.anno.isin(["Tcell","Tcell_CD8"]);md["CD4"]=False;md["cycling"]=False
    pts,G,meta=group_design(md);ans=None;gene=None
    with tarfile.open(b/"GSE159115_RAW.tar") as t:
        for member in t:
            sample=re.search(r"_(SI_\d+)_",member.name)[1]
            z=md[md["sample"]==sample]
            if z.empty:continue
            with h5py.File(io.BytesIO(t.extractfile(member).read())) as h:
                d=h["GRCh38"];bc=pd.Index([sample+"_"+k for k in d["barcodes"].asstr()[:]])
                cols=bc.get_indexer(z.index);assert min(cols)>=0
                X=sparse.csc_matrix((d["data"][:],d["indices"][:],d["indptr"][:]),shape=d["shape"][:])[:,cols]
                assert np.array_equal(np.asarray(X.sum(axis=0)).ravel(),z.total_UMI)
                if gene is None:gene=d["genes"].asstr()[:];labels=symbols(d["gene_names"].asstr()[:],gene)
                else:assert np.array_equal(gene,d["genes"].asstr()[:])
                v=(X@G[md.index.get_indexer(z.index)]).toarray()
                ans=v if ans is None else ans+v
    save("renal",labels,ans,pts,meta,False,False)

def crc():
    b=BASE/"GSE178341";meta=pd.read_csv(next(b.glob("*metatables*"))).set_index("cellID",verify_integrity=True)
    lab=pd.read_csv(next(b.glob("*cluster*"))).set_index("sampleID",verify_integrity=True)
    call=pd.read_csv(b/"malignancy.csv.gz",sep="\t").set_index("sampleID",verify_integrity=True)
    md=meta[(meta.SPECIMEN_TYPE=="T")&(meta.PROCESSING_TYPE=="unsorted")].join(lab,how="left")
    assert md.clTopLevel.notna().all()
    matched=call.isT.reindex(md.index);assert matched[md.clTopLevel=="Epi"].notna().all()
    md["patient"]=md.PID.astype(str);md["mal"]=md.clTopLevel.eq("Epi")&matched.eq(1)
    md["T"]=md.clMidwayPr.isin(["TCD4","TCD8","TZBTB16","Tgd"]);md["CD4"]=md.clMidwayPr.eq("TCD4")
    md["cycling"]=md.mal & md.cl295v11SubShort.eq("cE03")
    pd.crosstab(md.clTopLevel,md.clMidwayPr).to_csv(D/"crc_label_map.tsv",sep="\t")
    with h5py.File(next(b.glob("*.h5"))) as h:
        g=h["matrix"];bc=pd.Index(g["barcodes"].asstr()[:]);assert bc.is_unique and md.index.isin(bc).all()
        ordered=bc[bc.isin(md.index)];md=md.loc[ordered];pts,G,meta=group_design(md)
        loc=md.index.get_indexer(bc);ptr=g["indptr"][:];ng=len(g["features/name"])
        ans=np.zeros((ng,len(pts)*4))
        # The deposited HDF5 uses multi-gigabyte compression chunks. Decode each
        # dataset once, then process cell batches from the contiguous arrays.
        umi=g["data"][:];feature_index=g["indices"][:]
        for a in range(0,len(bc),2048):
            e=min(a+2048,len(bc)); ix=np.flatnonzero(loc[a:e]>=0)
            if not len(ix):continue
            start,stop=ptr[a],ptr[e];x=sparse.csc_matrix((umi[start:stop],feature_index[start:stop],ptr[a:e+1]-start),shape=(ng,e-a))
            block=(x[:,ix]@G[loc[a:e][ix]]).tocoo();np.add.at(ans,(block.row,block.col),block.data)
        labels=symbols(g["features/name"].asstr()[:],g["features/id"].asstr()[:])
    save("CRC",labels,ans,pts,meta)
def lung_setup():
    import xml.etree.ElementTree as et
    b=BASE/"GSE131907";f=next(b.glob("*.xlsx"));ns={"x":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(f) as z:
        ss=["".join(si.itertext()).strip() for si in et.fromstring(z.read("xl/sharedStrings.xml"))]
        table=[]
        for row in et.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//x:row",ns):
            vals={}
            for c in row.findall("x:c",ns):
                val=c.findtext("x:v","",ns)
                if val:vals[re.sub(r"\d+","",c.get("r"))]=ss[int(val)] if c.get("t")=="s" else val
            table.append(vals)
    frame=pd.DataFrame(table);header=next(i for i,r in frame.iterrows() if r.astype(str).str.contains('Patient id',case=False).any())
    frame=frame.rename(columns=frame.loc[header]).iloc[header+1:].copy()
    pcol=next(c for c in frame if isinstance(c,str) and c.lower().strip()=="patient id")
    scol=next(c for c in frame if isinstance(c,str) and c.lower().strip()=="samples")
    frame[pcol]=frame[pcol].ffill();mapping=frame.dropna(subset=[scol]).set_index(scol)[pcol]
    md=pd.read_csv(next(b.glob("*annotation*")),sep="\t").query("Sample_Origin=='tLung'").copy()
    md["patient"]=md.Sample.map(mapping);assert md.patient.notna().all(),(md.Sample.unique(),mapping.index.tolist()[:16])
    md["mal"]=md.Cell_type.eq("Epithelial cells")&md.Cell_subtype.isin(["tS1","tS2","tS3"])
    md["CD4"]=md.Cell_subtype.isin(["Naive CD4+ T","CD4+ Th","Treg","Exhausted Tfh"])
    md["T"]=md.Cell_type.eq("T lymphocytes")|md.CD4;md["cycling"]=False
    md[["Index","sample" if "sample" in md else "Sample","patient","mal","T","CD4"]].to_csv(cache/"lung_cells.tsv",sep="\t",index=False)
    _,_,meta=group_design(md);meta.assign(CD4_available=True,cycling_available=False).to_csv(cache/"lung_meta.tsv",sep="\t")
def lung_finish():
    meta=pd.read_csv(cache/"lung_meta.tsv",sep="\t",index_col=0)
    frames=[pd.read_csv(cache/("lung_native_"+g+".tsv"),sep="\t",index_col=0) for g in groups]
    pts=meta.index.tolist()
    save("LUAD",symbols(frames[0].index.astype(str)),np.column_stack([f[pts].values for f in frames]),pts,meta,True,False)
if __name__=="__main__":
    for what in sys.argv[1:] or ["wu","renal","crc","lung_setup"]:globals()[what]()

