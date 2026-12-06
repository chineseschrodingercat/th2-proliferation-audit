"""Cohort-level ssGSEA, random backgrounds, cross-family correlations and C1."""
import itertools, sys, os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata, ttest_ind
from r04_common import *

SIGNED=os.environ.get("R04_SIGNED")=="1"
target=OUT/"signed_sensitivity" if SIGNED else OUT
D=target/"T1";D.mkdir(exist_ok=True,parents=True)
F=target/"T3";F.mkdir(exist_ok=True,parents=True)
C=WORK/("pan_signed" if SIGNED else "pan");C.mkdir(exist_ok=True)
ends=pd.read_csv(ROOT/"Protocol/r04_endpoints.tsv",sep="\t").set_index("cancer")
families=family_sets()
excl=set().union(*(set(g) for g in families.values()))
independent=sorted(set(P["E2F_TARGETS"])-excl)
assert len(independent)>=10
F.joinpath("independent_E2F.txt").write_text("\n".join(independent)+"\n")
def prepare():
    clinical=pd.read_excel(RAW/"Sen2016/TCGA_CDR.xlsx",sheet_name="TCGA-CDR").set_index("bcr_patient_barcode",verify_integrity=True)
    imm=pd.read_excel(BASE/"TCGA/Thorsson_S1.xlsx",sheet_name="PanImmune_MS",
                      usecols=["TCGA Participant Barcode","Immune Subtype"]).set_index("TCGA Participant Barcode",verify_integrity=True)
    clinical["c1_label"]=imm["Immune Subtype"]
    raw=pd.read_csv(BASE/"TCGA/EBPlusPlus.tsv",sep="\t",index_col=0)
    gm=GeneMap()
    cols=list(raw.columns)
    audit=pd.DataFrame({"barcode":cols,"patient":[c[:12] for c in cols],"code":[c[13:15] for c in cols]})
    audit["cancer"]=audit.patient.map(clinical.type)
    regular=audit.code.eq("01")&~audit.cancer.eq("LAML")
    eligible=(regular|((audit.cancer=="LAML")&audit.code.isin(["03","09","01"])))&audit.cancer.notna()
    chosen=audit[eligible].sort_values("barcode").drop_duplicates("patient")
    audit["selected"]=audit.barcode.isin(chosen.barcode)
    audit.to_csv(D/"sample_flow.tsv",sep="\t",index=False)
    native=list(raw.index.astype(str));genes=[gm.resolve(*s.rsplit("|",1))[0] if "|" in s else gm.resolve(s)[0] for s in native]
    raw.index=genes
    seen=[]
    for cancer in ends.index:
        s=chosen[chosen.cancer==cancer]
        if len(s)==0:continue
        x=raw.loc[raw.index!="",s.barcode].copy()
        x.columns=s.patient.values
        bad=int(x.isna().any(axis=1).sum());negative=int((x<0).sum().sum());minimum=x.min().min()
        if SIGNED and negative==0:continue
        assert minimum>-1
        x=x.dropna()
        if not SIGNED:x=x.clip(lower=0)
        x=x.groupby(level=0,sort=True).mean()
        np.savez(C/f"{cancer}.npz",x=x.to_numpy(),genes=x.index.to_numpy(dtype=str),patients=x.columns.to_numpy(dtype=str))
        c=clinical.loc[x.columns].copy()
        def stage(col):
            return col.astype(str).str.upper().str.strip().str.extract(r"^(?:STAGE\s*)?(IV|III|II|I)[ABC]?(?:[123])?$")[0]
        c["stage"]=stage(c.ajcc_pathologic_tumor_stage).fillna(stage(c.clinical_stage))
        c["age"]=pd.to_numeric(c.age_at_initial_pathologic_diagnosis,errors="coerce")
        ep=ends.loc[cancer,"selected"]
        c["time"]=pd.to_numeric(c[ep+".time"],errors="coerce") if ep!="none" else np.nan
        c["event"]=pd.to_numeric(c[ep],errors="coerce") if ep!="none" else np.nan
        c[["stage","age","time","event","c1_label"]].assign(endpoint=ep).to_csv(C/f"{cancer}_clinical.tsv",sep="\t",index_label="patient")
        seen.append((cancer,len(x.columns),len(x),bad,negative,minimum))
    pd.DataFrame(seen,columns="cancer patients genes dropped_NA_rows negative_values original_min".split()).to_csv(D/"matrix_QC.tsv",sep="\t",index=False)
def single(k):
    saved=np.load(C/f"{k}.npz")
    frame=pd.DataFrame(np.log2(1+saved["x"]),index=saved["genes"],columns=saved["patients"])
    cl=pd.read_csv(C/f"{k}_clinical.tsv",sep="\t",index_col=0)
    primary={n:[g for g in v if g in frame.index] for n,v in CORE.items()}
    assert all(len(primary[n])>=.8*len(CORE[n]) for n in CORE)
    fallback=json.loads((C/"fallback_expression_bins.json").read_bytes())
    controls=random_sets(frame,primary,set(sum(P.values(),[])),SEED+list(ends.index).index(k),fallback)
    sets=dict(primary,**controls,**families,independent_E2F=independent)
    es,cm,coverage=score_sets(frame,sets)
    valid=coverage/np.array([len(g) if g else 1 for g in sets.values()])>=.8
    # The original lists, not the measured subset, determine family coverage.
    es[~valid]=np.nan;cm[~valid]=np.nan
    dfam=[];pc=[];c1=[];median_rows=[]
    for method,m in [("ssGSEA",es),("centered",cm)]:
        scores=pd.DataFrame(m.T,index=frame.columns,columns=sets)
        scores.index.name="patient"
        scores[list(primary)].to_csv(C/f"{k}_{method}_scores.tsv",sep="\t")
        # Store numeric controls in a compact native binary format readable by R.
        scores[list(controls)].to_numpy(dtype="<f8").T.copy(order="C").tofile(C/f"{k}_{method}_controls.bin")
        a=scores[list(primary)].corr(method="spearman")
        for n,h in itertools.combinations(primary,2):pc.append((k,method,n,h,len(scores),a.at[n,h]))
        e=scores["E2F_TARGETS"].rank().to_numpy()
        def corrs(matrix,ref):
            mat=rankdata(matrix,axis=1);mat-=mat.mean(axis=1,keepdims=True)
            v=ref-ref.mean()
            with np.errstate(divide="ignore",invalid="ignore"):return (mat@v)/np.sqrt((mat*mat).sum(axis=1)*sum(v*v))
        rr=corrs(m[4:3004],e)
        for name,bg,obs in [("del",rr[:1000],a.at["Th2_remaining","E2F_TARGETS"]),("match26",rr[1000:2000],a.at["Th2_full","E2F_TARGETS"]),("match18",rr[2000:],a.at["Th2_remaining","E2F_TARGETS"])]:
            median_rows.append((k,method,name,obs,*np.quantile(bg,[.025,.5,.975]),(1+(bg>=obs).sum())/1001))
        famrho=corrs(m[3004:-1],rankdata(m[-1]))
        for n,co,r in zip(families,coverage[3004:-1],famrho):
            dfam.append((k,method,n,int(co),len(families[n]),r))
        keep=cl.c1_label.isin([f"C{i}" for i in range(1,7)])
        for n in list(primary)[:3]:
            x=scores.loc[keep & cl.c1_label.eq("C1"),n];y=scores.loc[keep & cl.c1_label.ne("C1"),n]
            dx=x.mean()-y.mean();se=np.sqrt(x.var()/len(x)+y.var()/len(y)) if min(len(x),len(y))>1 else np.nan
            c1.append((k,method,n,len(x),len(y),int((~keep).sum()),x.median(),y.median(),dx,dx-1.96*se,dx+1.96*se,dx/scores.loc[keep,n].std()))
    for name,rows,columns in [
        ("paircorr",pc,"cancer method panel other patients rho"),
        ("family_corr",dfam,"cancer method signature measured defined rho"),
        ("C1",c1,"cancer method panel C1 others unknown median_C1 median_other difference lo hi difference_SD"),
        ("null_corr",median_rows,"cancer method random_type observed lo median hi upper_tail_p")]:
        pd.DataFrame(rows,columns=columns.split()).to_csv(C/f"{k}_{name}.tsv",sep="\t",index=False)
    pd.DataFrame([(n,",".join(g)) for n,g in controls.items()],columns=["draw","genes"]).to_csv(C/f"{k}_randomsets.tsv.gz",compression={"method":"gzip","mtime":0},sep="\t",index=False)
    print("scored",k,frame.shape,flush=True)
def combine():
    for tail,dest in [("paircorr",D),("family_corr",F),("C1",D),("null_corr",D)]:
        pd.concat([pd.read_csv(p,sep="\t") for p in sorted(C.glob(f"*_{tail}.tsv"))]).to_csv(dest/(tail+".tsv"),sep="\t",index=False)
def make_fallback():
    rows=[]
    for p in sorted(C.glob("*.npz")):
        data=np.load(p)
        x=pd.Series(np.log2(1+data["x"]).mean(axis=1),index=data["genes"])
        rows.append(pd.qcut(x.rank(method="first"),10,labels=False).reindex(P["Th2_full"]))
    med=pd.concat(rows,axis=1).median(axis=1).round().astype(int)
    (C/"fallback_expression_bins.json").write_text(json.dumps(med.to_dict()),encoding="utf-8")
if __name__=="__main__":
    mode=sys.argv[1] if len(sys.argv)>1 else "all"
    if mode in ("all","prepare"):prepare()
    if mode in ("all","scores"):
        make_fallback()
        keys=[k for k in ends.index if (C/f"{k}.npz").exists()]
        with ThreadPoolExecutor(3) as pool:list(pool.map(single,keys))
        combine()

