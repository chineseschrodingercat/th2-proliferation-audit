"""After-lock diagnostic restricted to the observed intersection of original DICE members."""
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from r06_inputs import ROOT,OUT,PROTOCOL,verify_lock
from r06_P2 import load_panels,OLD,depmap
from r04_common import score_sets

def main():
    verify_lock(PROTOCOL/"r06_P2_diagnostic_lock.json")
    sets,meta=load_panels();meta=meta[meta.primary]
    dx,lineages=depmap();common=set(dx.index)
    paths=sorted((OLD/"pan").glob("*.npz"))
    for path in paths:
        with np.load(path) as z:common.intersection_update(z["genes"])
    parent=OUT/"P2";dest=parent/"coverage_diagnostic";dest.mkdir(exist_ok=True)
    e2f=(parent/"E2F_common.txt").read_text().splitlines()
    panels={k:sorted(set(sets[k])&common) for k in meta.index};panels["E2F"]=e2f
    assert len(e2f)>=30 and all(set(e2f).isdisjoint(panels[k]) for k in meta.index)
    h=pd.read_csv(ROOT/"Data/raw/HGNC/hgnc_complete_set.txt",sep="\t",usecols=["symbol","locus_type"],dtype=str).set_index("symbol").locus_type.to_dict()
    membership=[(k,g,g in common,h.get(g,"unknown")) for k in meta.index for g in sets[k]]
    pd.DataFrame(membership,columns="signature gene common_measured HGNC_locus_type".split()).to_csv(dest/"members.tsv",sep="\t",index=False)
    measures=[]
    def score(frame,domain,splits):
        mat,_,cov=score_sets(frame,panels);keys=list(panels);assert all(cov[i]==len(panels[k]) for i,k in enumerate(keys[:-1]))
        for name,ii in splits.items():
            if len(ii)<5:continue
            for i,k in enumerate(keys[:-1]):
                rho=spearmanr(mat[i,ii],mat[-1,ii]).statistic
                measures.append((domain,name,len(ii),k,int(cov[i]),rho))
    for path in paths:
        with np.load(path) as z:
            arr=np.log2(1+z["x"]);score(pd.DataFrame(arr,index=z["genes"]),"TCGA",{path.stem:np.arange(arr.shape[1])})
    score(dx,"DepMap",{k:dx.columns.get_indexer(x.index) for k,x in lineages.groupby(lineages)})
    d=pd.DataFrame(measures,columns="domain cohort n signature measured rho".split())
    d.to_csv(dest/"cohort_rho.tsv",sep="\t",index=False)
    med=d.groupby(["signature","domain"]).rho.median().unstack().join(meta[["lineage","exposure","pair_id","cluster"]]);med["original_members"]=100;med["measured_members"]=[len(panels[k]) for k in med.index]
    med.to_csv(dest/"signature_medians.tsv",sep="\t")
    pairs=[]
    for pair,p in med.groupby("pair_id"):
        z=p.set_index("exposure")
        pairs.append((pair,z.at["activated","cluster"],z.at["activated","TCGA"]-z.at["resting","TCGA"],z.at["activated","DepMap"]-z.at["resting","DepMap"]))
    out=pd.DataFrame(pairs,columns="pair_id cluster TCGA_delta DepMap_delta".split());out.to_csv(dest/"paired_differences.tsv",sep="\t",index=False)
    out.groupby("cluster")[["TCGA_delta","DepMap_delta"]].mean().to_csv(dest/"source_means.tsv",sep="\t")
if __name__=="__main__":main()
