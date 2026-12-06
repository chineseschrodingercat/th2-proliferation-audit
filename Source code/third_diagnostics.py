"""Additional endpoints selected after identifying sample and release discrepancies."""
import re
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from definitions import RAW
from three_cohort_common import OUT,SEED,panels,bootcorr,rho
from renal_scores import score
from sen2016_extension import published


def pathology():
    out=OUT/"Wu"
    raw=pd.read_excel(RAW/"GSE176078/Wu_supp_tables.xlsx",sheet_name=0,header=3)
    raw=raw[raw["Case ID"].notna()].copy()
    raw["key"]=raw["Case ID"].astype(str).str.replace("-","",regex=False)
    assert raw.key.is_unique
    refs=pd.read_csv(out/"sc_patient_measurements.tsv",sep="\t").query("paired").copy()
    refs["normalized_key"]=refs["sample"].str.removeprefix("CID").str.replace(r"[AN]$","",regex=True)
    df=refs.merge(raw,left_on="normalized_key",right_on="key",validate="one_to_one")
    assert len(df)==24
    df["literal_ID"]=df["sample"].str.removeprefix("CID")==df["Case ID"].astype(str)
    def convert(value):
        if isinstance(value,(int,float)):return (100*float(value),)*3
        s=str(value).strip().replace("~","").replace("%","")
        if s[0]==">":
            lo=float(s[1:]);return lo,(lo+100)/2,100.
        if "-" in s:
            lo,hi=map(float,s.split("-"));return lo,(lo+hi)/2,hi
        return (float(s),)*3
    bounds=np.array([convert(v) for v in df.Ki67])
    df[["low","mid","high"]]=bounds
    df[["sample","Case ID","literal_ID","Ki67","low","mid","high","Treatment status","subtype","malignant_cells"]].to_csv(out/"pathology_link.tsv",sep="\t",index=False)
    scores=pd.read_csv(out/"real_bulk_scores.tsv",sep="\t")
    table=scores.merge(df,on="sample",validate="many_to_one")
    results=[];delta=[]
    for method,part in table.groupby("method"):
        for group,d in [("all_24",part),("literal_ID",part[part.literal_ID]),("untreated_label",part[part["Treatment status"].eq("Naïve")])]:
            for k in ["Th2_full","Th2_candidate8","Th2_remaining","E2F_TARGETS","G2M_CHECKPOINT"]:
                for bound in ["mid","low","high"]:
                    results.append((method,group,k,bound,*bootcorr(d[k],d[bound])))
                a=d[[k,"mid","CD4_fraction"]].to_numpy()
                r=rho(a[:,0],a[:,1])-rho(a[:,0],a[:,2])
                ids=np.random.default_rng(SEED).integers(0,len(a),(1000,len(a)))
                v=rankdata(a[ids],axis=1);v-=v.mean(axis=1,keepdims=True);v/=np.sqrt((v*v).sum(axis=1,keepdims=True))
                dif=(v[:,:,0]*(v[:,:,1]-v[:,:,2])).sum(axis=1)
                delta.append((method,group,k,len(d),r,*np.nanquantile(dif,[.025,.975])))
    pd.DataFrame(results,columns="method group panel Ki67_convention n rho low95 high95".split()).to_csv(out/"pathology_Ki67.tsv",sep="\t",index=False)
    pd.DataFrame(delta,columns="method group panel n delta_Ki67_minus_CD4 low95 high95".split()).to_csv(out/"pathology_paired_difference.tsv",sep="\t",index=False)


def xena_release():
    out=OUT/"Sen2016";x=pd.read_csv(RAW/"Sen2016/KIRC_HiSeqV2.gz",sep="\t",index_col=0)
    x=x.loc[:,x.columns.str.endswith("-01")]
    refs=published()
    from definitions import LIT
    s1=pd.read_excel(LIT/"Senbabaoglu2016/MOESM2.xlsx",sheet_name="Table S1",header=2)
    ranks=rankdata(x,axis=0)
    rows=[]
    for k,label in {"Th2_full":"Th2 cells","B_cells":"B cells","CD8":"CD8 T cells","T_cells":"T cells"}.items():
        genes=s1.loc[(s1["Cell type"]==label)&(s1["in RNA-SEQ"]=="YES"),"Symbol"]
        present=x.index.intersection(genes)
        v=pd.Series(score(ranks,x.index.get_indexer(present)),index=x.columns)
        d=pd.concat([refs[k].rename("pub"),v.rename("recalc")],axis=1,join="inner").dropna()
        rows.append(("UCSC_HiSeqV2_native",k,*bootcorr(d.pub,d.recalc),d.pub.corr(d.recalc),len(present)))
    pd.DataFrame(rows,columns="release panel n spearman lo hi pearson members".split()).to_csv(out/"xena_release_diagnostic.tsv",sep="\t",index=False)


if __name__=="__main__":
    pathology();xena_release()

