"""Reconstruct patient-by-lineage raw expression, including fixed malignant-cell subsets."""
import hashlib,io,re,subprocess,tarfile
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from r05_metadata import metadata,COHORTS,R5,P
from r04_common import RAW,BASE,ROOT,WORK
from r04_sc_aggregate import symbols
GROUPS=["TNK","BP","MY","GR","SV","MAL","OIMM","OTHER","S20","S50"]

def setup(k):
    md=metadata(k);mapping=pd.read_csv(P/"r05_cell_labels.tsv",sep="\t").query("cohort==@k").set_index("label").group
    assert (md.label.map(mapping)==md.group).all()
    pts=sorted(md.patient.unique());n=len(pts);codes=md.patient.map(dict(zip(pts,range(n)))).to_numpy()
    groups=md.group.map({g:i for i,g in enumerate(GROUPS)}).to_numpy()
    rows=[np.arange(len(md))];cols=[groups*n+codes]
    valid=pd.DataFrame(False,index=pts,columns=["S20","S50"])
    for p in pts:
        mal=md.index[(md.patient==p)&(md.group=="MAL")].sort_values()
        other=(md.patient==p).sum()-len(mal)
        for f,s in [(0.2,"S20"),(0.5,"S50")]:
            if not other or len(mal)/(len(mal)+other)<f:continue
            desired=round(other*f/(1-f));seed=int.from_bytes(hashlib.sha256(f"9052026,{k},{p},{s}".encode()).digest()[:8],"little")
            sel=np.random.default_rng(seed).choice(len(mal),desired,replace=False)
            ix=md.index.get_indexer(mal[sel]);rows.append(ix);cols.append(GROUPS.index(s)*n+codes[ix]);valid.at[p,s]=True
    G=sparse.csr_matrix((np.ones(sum(map(len,rows)),np.int32),(np.concatenate(rows),np.concatenate(cols))),shape=(len(md),n*len(GROUPS)))
    counts=np.asarray(G.sum(axis=0)).reshape(len(GROUPS),n).T
    qc=pd.DataFrame(counts,index=pts,columns=GROUPS).join(valid.add_suffix("_reachable"))
    qc.to_csv(R5/(k+"_cells.tsv"),sep="\t",index_label="patient")
    return md,pts,G

def agg(k):
    md,pts,G=setup(k)
    if k=="breast":
        with tarfile.open(next((RAW/"GSE176078").glob("*.tar.gz"))) as tar:
            lookup={m.name.split("/")[-1]:m for m in tar if m.isfile()}
            get=lambda n:tar.extractfile(lookup[n])
            genes=symbols(pd.read_csv(get("count_matrix_genes.tsv"),header=None)[0]);bc=pd.read_csv(get("count_matrix_barcodes.tsv"),header=None)[0]
            X=mmread(get("count_matrix_sparse.mtx")).tocsr()
        ind=md.index.get_indexer(bc);assert min(ind)>=0 and len(ind)==len(md)
        a=(X@G[ind]).toarray()
    elif k=="renal":
        a=None
        with tarfile.open(RAW/"GSE159115/GSE159115_RAW.tar") as tar:
            for m in tar:
                sample=re.search(r"_(SI_\d+)_",m.name)[1];sub=md[md["sample"]==sample]
                if sub.empty:continue
                with h5py.File(io.BytesIO(tar.extractfile(m).read())) as h:
                    d=h["GRCh38"];bc=pd.Index([sample+"_"+s for s in d["barcodes"].asstr()[:]])
                    ix=bc.get_indexer(sub.index);assert min(ix)>=0
                    X=sparse.csc_matrix((d["data"][:],d["indices"][:],d["indptr"][:]),shape=d["shape"][:])[:,ix]
                    if a is None:
                        genes=symbols(d["gene_names"].asstr()[:],d["genes"].asstr()[:]);a=np.zeros((len(genes),G.shape[1]),np.int64)
                    a+=(X@G[md.index.get_indexer(sub.index)]).toarray()
    elif k=="CRC":
        with h5py.File(next((BASE/"GSE178341").glob("*.h5"))) as h:
            d=h["matrix"];bc=pd.Index(d["barcodes"].asstr()[:]);loc=md.index.get_indexer(bc);assert (loc>=0).sum()==len(md)
            genes=symbols(d["features/name"].asstr()[:],d["features/id"].asstr()[:])
            ptr=d["indptr"][:];data=d["data"][:];idx=d["indices"][:];a=np.zeros((len(genes),G.shape[1]),np.int64)
            for start in range(0,len(bc),4096):
                stop=min(len(bc),start+4096);ix=np.flatnonzero(loc[start:stop]>=0)
                if not len(ix):continue
                l,h=ptr[start],ptr[stop];X=sparse.csc_matrix((data[l:h],idx[l:h],ptr[start:stop+1]-l),shape=(len(genes),stop-start))
                block=(X[:,ix]@G[loc[start:stop][ix]]).tocoo();np.add.at(a,(block.row,block.col),block.data)
    else:
        c=G.tocoo();pd.DataFrame({"cell":md.index[c.row],"col":c.col+1}).to_csv(R5/"lung_design.tsv",sep="\t",index=False)
        subprocess.run(["Rscript","--vanilla",str(ROOT/"Source code/r05_lung.R"),str(G.shape[1])],check=True)
        genes=symbols((R5/"lung_native_genes.txt").read_text().splitlines())
        a=np.fromfile(R5/"lung_sums.bin",dtype="<f8").reshape((len(genes),G.shape[1]),order="F").astype("int64")
    mapped=pd.DataFrame(a,index=genes);mapped=mapped[mapped.index!=""].groupby(level=0,sort=True).sum()
    cube=mapped.values.reshape(len(mapped),len(GROUPS),len(pts)).transpose(1,0,2)
    lib=a.sum(0).reshape(len(GROUPS),len(pts))
    np.savez_compressed(R5/(k+"_groups.npz"),cube=cube,library=lib,genes=np.array(mapped.index,dtype=str),pts=np.array(pts,dtype=str))
    # Full expression for each patient must equal the prior, independent all-cell aggregation.
    ref=pd.read_csv(WORK/"sc"/(k+"_all.tsv.gz"),sep="\t",index_col=0)
    assert list(ref.index)==list(mapped.index) and list(ref.columns)==pts
    np.testing.assert_array_equal(cube[:8].sum(axis=0),ref.to_numpy())
if __name__=="__main__":
    for k in COHORTS:agg(k)
