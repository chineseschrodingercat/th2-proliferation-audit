"""Formal SCAN-B scoring and repeatability on explicitly paired libraries."""
import csv
import gzip
import re

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from definitions import RAW
from three_cohort_common import OUT,SEED,map_matrix,panels,score_matrix,rho

base=RAW/"GSE96058"
out=OUT/"SCANB"


def metadata():
    tables=[]
    for f in sorted(base.glob("*series_matrix*")):
        vals={}
        with gzip.open(f,"rt",encoding="utf-8") as h:
            for r in csv.reader(h,delimiter="\t"):
                if not r: continue
                if r[0] in ("!Sample_title","!Sample_geo_accession"):
                    vals[{"!Sample_title":"sample","!Sample_geo_accession":"gsm"}[r[0]]]=r[1:]
                elif r[0]=="!Sample_characteristics_ch1":
                    key=r[1].partition(": ")[0]
                    vals[key]=[s.partition(": ")[2] for s in r[1:]]
        tables.append(pd.DataFrame(vals).assign(platform=re.search(r"GPL\d+",f.name)[0]))
    m=pd.concat(tables).set_index("sample",verify_integrity=True)
    assert m.gsm.is_unique and m.index.str.fullmatch(r"F\d+(repl)?").all()
    m["individual"]=m.index.str.replace(r"repl$","",regex=True)
    m["repeat"]=m.index.str.endswith("repl")
    return m


def main():
    out.mkdir(exist_ok=True,parents=True)
    md=metadata()
    prim=md[~md["repeat"]]; dup=md[md["repeat"]]
    assert len(prim)==3273 and len(dup)==136 and dup.individual.isin(prim.index).all()
    pp=prim.loc[dup.individual].reset_index()
    pairs=pd.DataFrame({"individual":dup.individual.values,"repeat_sample":dup.index,"primary_gsm":pp.gsm,
        "repeat_gsm":dup.gsm.values,"primary_platform":pp.platform,"repeat_platform":dup.platform.values,
        "primary_external":pp["scan-b external id"],"repeat_external":dup["scan-b external id"].values})
    for col in ["age at diagnosis","er status","overall survival days","overall survival event"]:
        pairs[col+"_match"]=pp[col].values==dup[col].values
    pairs.to_csv(out/"paired_libraries.tsv",sep="\t",index=False)
    d=pd.read_csv(next(base.glob("*transformed.csv.gz")),index_col=0)
    assert set(d.columns)==set(md.index)
    sels=panels()
    sels["old_prolif"]="CCNB1 CDC20 NUF2 CEP55 NDC80 MKI67 PTTG1 RRM2 TYMS UBE2C".split()
    old=d.loc[sorted(set(sum((sels[k] for k in ["Th2_full","old_prolif"]),[])))].copy()
    x=map_matrix(d);del d
    scores,coverage=score_matrix(x,sels,~x.columns.str.endswith("repl"));del x
    for k in ("Th2_full","Th2_candidate8","Th2_remaining","old_prolif"):
        a=old.loc[sels[k]]; r=a.loc[:,~a.columns.str.endswith("repl")]
        md["legacy_"+k]=((a.sub(r.mean(axis=1),axis=0)).div(r.std(axis=1),axis=0)).mean(axis=0)
    md.to_csv(out/"sample_metadata.tsv",sep="\t")
    coverage.to_csv(out/"coverage.tsv",sep="\t",index=False)
    assert (coverage.mapped/coverage.defined>=.8).all()
    scores.to_csv(out/"scores.tsv",sep="\t",index=False)
    rows=[]
    for method,s in scores.groupby("method"):
        s=s.set_index("sample")
        for panel in sels:
            orig=s.loc[prim.index,panel]
            a=(s.loc[dup.individual,panel].to_numpy()-orig.mean())/orig.std()
            b=(s.loc[dup.index,panel].to_numpy()-orig.mean())/orig.std()
            for stratum,mask in {"all":np.ones(len(a),bool),"same_platform":pairs.primary_platform.eq(pairs.repeat_platform),
                                 "cross_platform":pairs.primary_platform.ne(pairs.repeat_platform)}.items():
                aa,bb=a[mask],b[mask]
                if len(aa)<3:continue
                delta=bb-aa
                def stats(v,w,axis):
                    vm=np.mean(v,axis=axis,keepdims=True);wm=np.mean(w,axis=axis,keepdims=True)
                    ccc=2*np.mean((v-vm)*(w-wm),axis=axis)/(np.var(v,axis=axis)+np.var(w,axis=axis)+np.squeeze((vm-wm)**2,axis=axis))
                    rv=rankdata(v,axis=axis);rw=rankdata(w,axis=axis)
                    rv-=np.mean(rv,axis=axis,keepdims=True);rw-=np.mean(rw,axis=axis,keepdims=True)
                    return np.sum(rv*rw,axis=axis)/np.sqrt(np.sum(rv**2,axis=axis)*np.sum(rw**2,axis=axis)),ccc
                rr,ccc=stats(aa,bb,0); ix=np.random.default_rng(SEED).integers(0,len(aa),(1000,len(aa)))
                rs,cs=stats(aa[ix],bb[ix],1)
                rows.append((method,panel,stratum,len(aa),rr,*np.quantile(rs,[.025,.975]),ccc,*np.quantile(cs,[.025,.975]),
                             delta.mean(),delta.mean()-1.96*delta.std(ddof=1),delta.mean()+1.96*delta.std(ddof=1)))
    pd.DataFrame(rows,columns="method panel stratum pairs rho rho_lo rho_hi CCC CCC_lo CCC_hi bias_SD loa_low loa_high".split()).to_csv(out/"repeatability.tsv",sep="\t",index=False)
    print("SCAN-B",len(prim),len(dup),[(k,int(v)) for k,v in pairs.filter(like="_match").sum().items()])

if __name__=="__main__":main()

