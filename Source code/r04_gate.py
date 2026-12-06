import json
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
from r04_common import *
out=OUT/"T1";by=out/"by_cancer"

def main():
    fits=pd.concat([pd.read_csv(p,sep="\t") for p in sorted(by.glob("*_fits.tsv"))],ignore_index=True)
    meta=pd.concat([pd.read_csv(p,sep="\t") for p in sorted(by.glob("*_meta.tsv"))],ignore_index=True)
    nulls=pd.concat([pd.read_csv(p,sep="\t") for p in sorted(by.glob("*_nulls.tsv"))],ignore_index=True)
    assert fits.cancer.nunique()==meta.cancer.nunique()==33
    fits["BH_q"]=np.nan
    for _,subset in fits[fits.p.notna()].groupby(["method","endpoint","adjusted","model"]):
        fits.loc[subset.index,"BH_q"]=false_discovery_control(subset.p)
    fits.to_csv(out/"Cox_models.tsv",sep="\t",index=False)
    nulls.to_csv(out/"null_survival.tsv",sep="\t",index=False)
    allpool=[];gate=[]
    for method,sub in meta.groupby("method"):
        a=fits[(fits.method==method)&fits.adjusted & fits.model.eq("Th2_full")].set_index("cancer")
        b=fits[(fits.method==method)&fits.adjusted & fits.model.eq("Th2_remaining")].set_index("cancer")
        for row in sub.itertuples():
            i=a.loc[row.cancer];j=b.loc[row.cancer];sel=i.status=="ok" and i.lo>1
            residual=j.status=="ok" and ((j.lo<=1<=j.hi) or j.HR<1)
            gate.append((method,row.cancer,row.endpoint,row.n,row.events,row.stage_used,i.status,i.HR,i.lo,i.hi,
                         j.status,j.HR,j.lo,j.hi,row.delta,row.se,row.boot_success,sel,sel and residual))
        for scope,s in [("all_estimable",sub),("PFI_only",sub[sub.endpoint=="PFI"]),("OS_only",sub[sub.endpoint=="OS"])]:
            allpool.append(dict(method=method,scope=scope,**re_meta(s.delta,s.se)))
    g=pd.DataFrame(gate,columns="method cancer endpoint n events stage_used full_status full_HR full_lo full_hi rest_status rest_HR rest_lo rest_hi delta SE bootstrap_success A A_residual_rule".split())
    g.to_csv(out/"gate_by_cancer.tsv",sep="\t",index=False)
    p=pd.DataFrame(allpool);p.to_csv(out/"paired_random_effects.tsv",sep="\t",index=False)
    meta.to_csv(out/"paired_bootstrap.tsv",sep="\t",index=False)
    s=g[g.method=="ssGSEA"];selected=s[s.A];r=p[(p.method=="ssGSEA")&(p.scope=="all_estimable")].iloc[0]
    gate1=len(selected)>=5;gate2=float(r.lo)>0;gate3=len(selected)>0 and selected.A_residual_rule.sum()*3>=2*len(selected)
    dec={"A":selected.cancer.to_list(),"A_size":len(selected),"A_residual_count":int(selected.A_residual_rule.sum()),
         "test1":bool(gate1),"test2":bool(gate2),"test3":bool(gate3),"estimable":int(r.k),
         "classification":"pan_cancer" if gate1 and gate2 and gate3 else "partial" if gate2 else "focused"}
    (out/"gate.json").write_text(json.dumps(dec,indent=2)+"\n",encoding="utf8")
    # Raw subtype summaries complement C1 versus all other classified samples.
    summary=[]
    for f in sorted((WORK/"pan").glob("*_clinical.tsv")):
        cancer=f.name.split("_")[0];cl=pd.read_csv(f,sep="\t",index_col=0)
        for method in ["ssGSEA","centered"]:
            scores=pd.read_csv(f.parent/f"{cancer}_{method}_scores.tsv",sep="\t",index_col=0).join(cl.c1_label)
            for label,d in scores.groupby("c1_label"):
                for k in LABELS[:3]:summary.append((cancer,method,label,k,len(d),d[k].mean(),d[k].median(),d[k].std()))
    pd.DataFrame(summary,columns="cancer method subtype panel n mean median SD".split()).to_csv(out/"six_subtypes.tsv",sep="\t",index=False)
    print(dec,r.to_dict())
if __name__=="__main__":main()

