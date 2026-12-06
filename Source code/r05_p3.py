"""Leave-one-member-out coexpression profiles using the frozen TCGA rank background."""
import json
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from r04_common import CORE, WORK, ROOT, BASE, GeneMap, family_sets

DEST=ROOT/"Results/round05/P3"
PANELS={**CORE,"pan_T":family_sets()["Bindea_S1|T cells"]}

def unit_rows(a):
    a=rankdata(a,axis=1);a-=a.mean(axis=1,keepdims=True)
    lengths=np.linalg.norm(a,axis=1,keepdims=True)
    return np.divide(a,lengths,out=np.full_like(a,np.nan),where=lengths>0)

def correlations(x,genes):
    profiles={};base=unit_rows(x);N=len(genes)
    subsets={k:np.flatnonzero(np.isin(genes,v)) for k,v in PANELS.items()}
    # Ranking in patient-wise blocks limits peak RAM.
    ranks={k:np.empty((len(ix),x.shape[1])) for k,ix in subsets.items()}
    for start in range(0,x.shape[1],40):
        sl=slice(start,start+40); rr=rankdata(x[:,sl],axis=0)
        for k,ix in subsets.items():ranks[k][:,sl]=rr[ix]
    for k,idx in subsets.items():
        r=ranks[k];w=r**.25;A=(r*w).sum(0);B=w.sum(0);S=r.sum(0);T=N*(N+1)/2
        full=A/B-(T-S)/(N-len(idx))
        profiles[k]=base@unit_rows(full[None,:])[0]
        loo=(A-r*w)/(B-w)-(T-S+r)/(N-len(idx)+1)
        profiles[k][idx]=np.einsum("ij,ij->i",base[idx],unit_rows(loo))
    return pd.DataFrame(profiles,index=pd.Index(genes,name="gene"))

def main():
    DEST.mkdir(exist_ok=True,parents=True)
    gm=GeneMap()
    go={gm.resolve(g)[0] for g in json.loads((BASE/"MSigDB/GOBP_CELL_CYCLE.json").read_bytes())["GOBP_CELL_CYCLE"]["geneSymbols"]}-{""}
    comparisons=[];tops=[];files=[]
    for path in sorted((WORK/"pan").glob("*.npz")):
        with np.load(path) as data:
            genes=data["genes"];x=np.log2(1+data["x"]);result=correlations(x,genes); n=x.shape[1]
        result.insert(0,"cancer",path.stem);result["GO_cycle"]=result.index.isin(go)
        files.append(result)
        for k in PANELS:
            if k=="E2F_TARGETS":continue
            d=result.dropna(subset=[k,"E2F_TARGETS"]);r=d[k].corr(d.E2F_TARGETS)
            top=result.dropna(subset=[k]).sort_values([k,"gene"],ascending=[False,True]).head(100)
            comparisons.append((path.stem,k,n,len(d),r,r*r,int(top.GO_cycle.sum())))
            for i,row in enumerate(top.itertuples(),1):tops.append((path.stem,k,i,row.Index,getattr(row,k),row.GO_cycle))
    pd.concat(files).to_csv(DEST/"genome_rho.tsv.gz",sep="\t",compression={"method":"gzip","mtime":0})
    pd.DataFrame(tops,columns="cancer panel rank gene rho GO_cycle".split()).to_csv(DEST/"top100.tsv",sep="\t",index=False)
    counts=pd.DataFrame(comparisons,columns="cancer panel patients genes r R2 top100_GO".split())
    counts.to_csv(DEST/"by_cancer.tsv",sep="\t",index=False)
    counts.groupby("panel")[["r","R2","top100_GO"]].agg(["median","min","max"]).to_csv(DEST/"summary.tsv",sep="\t")
if __name__=="__main__":main()
