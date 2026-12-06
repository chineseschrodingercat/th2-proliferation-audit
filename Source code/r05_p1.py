"""Quantify raw signature origins and paired patient-level tracking for round five."""
import warnings
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from r05_cells import GROUPS
from r05_metadata import R5,ROOT,RAW,COHORTS,P
from r04_common import design,score_sets,family_sets,CORE
from three_cohort_common import map_matrix
OUT=ROOT/"Results/round05/P1"
META=pd.read_csv(P/"r05_signature_targets_corrected.tsv",sep="\t").set_index("signature")
ALL=family_sets();SETS={k:ALL[k] for k in META.index}
IMM=("TNK","BP","MY","GR","OIMM")
REFS=("target","malignant","malignant_E2F","stroma")
SOURCES=("target","malignant","stroma","other_immune","other")
B=1000

def unit(a,axis):
    z=rankdata(a,axis=axis);z-=z.mean(axis=axis,keepdims=True)
    norm=np.sqrt(np.sum(z*z,axis=axis,keepdims=True))
    return np.divide(z,norm,out=np.full_like(z,np.nan),where=norm>0)

def grade(source,r,hi):
    if not np.isfinite([source,r,hi]).all():return "NR"
    if source>=.5 and r>=.5:return "A"
    if source<.2 or (r<.2 and hi<.5):return "C"
    return "B"

class Tracker:
    def __init__(self,seed):
        self.seed=seed; self.draws={};self.ref_cache={}
    def compare(self,x,y,key,score_cache):
        valid=np.isfinite(x)&np.isfinite(y)
        a=x[valid];n=len(a);v=y[valid]
        if n<5 or np.ptp(a)==0 or np.ptp(v)==0:return n,np.nan,np.full(B,np.nan)
        mask=valid.tobytes()
        if mask not in self.draws:self.draws[mask]=np.random.default_rng(self.seed).integers(n,size=(B,n))
        ix=self.draws[mask]
        ky=(key,mask)
        if ky not in self.ref_cache:self.ref_cache[ky]=unit(v[ix],1)
        if mask not in score_cache:score_cache[mask]=unit(a[ix],1)
        boots=(score_cache[mask]*self.ref_cache[ky]).sum(1)
        return n,unit(a,0)@unit(v,0),boots

def ci(b):
    if np.isfinite(b).sum()<900:return np.nan,np.nan
    return tuple(np.nanquantile(b,[.025,.975]))

def analyze(cohorts=COHORTS, output_dir=OUT, input_dirs=None, seed_order=None):
    input_dirs = input_dirs or {}
    seed_order = list(cohorts) if seed_order is None else list(seed_order)
    output_dir.mkdir(exist_ok=True,parents=True)
    table=[];origins=[];sc_rows=[];boot={};flows=[];coverage=[]
    for k in cohorts:
        kid=seed_order.index(k)
        inputs=input_dirs.get(k,R5)
        z=np.load(inputs/(k+"_groups.npz"));cube=z["cube"];genes=z["genes"];pts=z["pts"];library=z["library"]
        q=pd.read_csv(inputs/(k+"_cells.tsv"),sep="\t",index_col=0,dtype={"patient":str}).loc[pts]
        base=cube[:8];lookup={g:i for i,g in enumerate(GROUPS)};M,cov=design(genes,SETS)
        available={g for g in GROUPS[:8] if q[g].sum()>0}
        for i,key in enumerate(SETS):coverage.append((k,key,cov[i],len(SETS[key])))
        scenarios=["native","matched20","down20","matched50","down50"]+(["Wu_bulk"] if k=="breast" else [])
        for scenario in scenarios:
            filt=np.ones(len(pts),bool);malidx=lookup["MAL"];scores_bulk=None;bulk_cov=None
            if scenario=="Wu_bulk":
                mat=pd.read_csv(next((RAW/"GSE176078").glob("*bulkRNA*")),sep="\t",index_col=0);filt=np.isin(pts,mat.columns)
                frame=map_matrix(mat.loc[:,pts[filt]]);frame=np.log2(1+1e6*frame.div(mat[pts[filt]].sum(0)))
                scores_bulk,_,bulk_cov=score_sets(frame,SETS)
                for i,key in enumerate(SETS):coverage.append(("Wu_bulk",key,bulk_cov[i],len(SETS[key])))
            if scenario[-2:] in ("20","50"):
                tag="S"+scenario[-2:];filt=q[tag+"_reachable"].to_numpy()
                if scenario.startswith("down"):malidx=lookup[tag]
            if not filt.any():continue
            names=pts[filt];mal=cube[malidx][:,filt]
            raw=base.sum(0)[:,filt]-base[lookup["MAL"]][:,filt]+mal
            freq=q.iloc[:,:8].copy().loc[names];freq["MAL"]=q.loc[names,GROUPS[malidx]]
            count=freq.sum(1);freq=freq.div(count,axis=0)
            for name in names:flows.append((k,scenario,name,int(count[name]),freq.loc[name,"MAL"]))
            if scores_bulk is None:
                full_depth=library[:8].sum(0)[filt]-library[lookup["MAL"],filt]+library[malidx,filt]
                scores,_,_=score_sets(pd.DataFrame(np.log2(1+1e6*raw/full_depth),index=genes,columns=names),SETS);meas=cov
            else:scores=scores_bulk;meas=bulk_cov
            maldepth=library[malidx,filt];malE=np.divide(mal[np.isin(genes,CORE["E2F_TARGETS"])].sum(0)*1e4,maldepth,out=np.full(len(names),np.nan),where=maldepth>0)
            if k in COHORTS and malidx==lookup["MAL"]:
                prev=pd.read_csv(ROOT/"Results/round04/T4"/(k+"_scores_refs.tsv"),sep="\t",index_col=0)
                np.testing.assert_allclose(malE,prev.loc[names,"malignant_E2F"].values,rtol=1e-12,equal_nan=True)
            counts={g:M@(mal if g=="MAL" else base[lookup[g]][:,filt]) for g in GROUPS[:8]}
            total=M@raw
            track=Tracker(9052026+kid)
            for i,key in enumerate(SETS):
                tgt=META.at[key,"target"];ok_target=tgt in available
                denom=total[i];valid_gene=cov[i]>=.8*len(SETS[key])
                other_immune=sum(counts[g][i] for g in IMM if g!=tgt)
                # For unmapped targets, decomposition into target and other immune is undefined.
                num=[counts[tgt][i] if ok_target else np.full(len(names),np.nan),counts["MAL"][i],counts["SV"][i],
                     other_immune if ok_target else np.full(len(names),np.nan),counts["OTHER"][i]]
                with np.errstate(invalid="ignore",divide="ignore"):shares=np.asarray(num)/denom
                if ok_target and valid_gene:np.testing.assert_allclose(shares[:,denom>0].sum(0),1,atol=1e-12)
                x=scores[i].copy()
                if meas[i]<.8*len(SETS[key]) or not valid_gene:x[:]=np.nan
                scache={};med=np.full(5,np.nan)
                valid=np.isfinite(x)&(denom>0)
                if valid_gene and valid.any():
                    med=np.array([np.median(s[valid]) if np.isfinite(s[valid]).all() else np.nan for s in shares])
                target_ref=freq[tgt].values if ok_target else np.full(len(names),np.nan)
                refs=(target_ref,freq.MAL.values,malE,freq.SV.values)
                for ref,y in zip(REFS,refs):
                    n,r,b=track.compare(np.where(valid,x,np.nan) if ref=="target" else x,y,(tgt if ref=="target" else ref),scache)
                    lo,hi=ci(b);table.append((k,scenario,key,ref,n,r,lo,hi,int(np.isfinite(b).sum())))
                    if ref=="target":
                        elig=n>=5 and np.isfinite([med[0],r,hi]).all()
                        sc_rows.append((k,scenario,key,int(valid.sum()),*med,r,lo,hi,grade(med[0],r,hi),elig))
                    if scenario!="Wu_bulk" and np.isfinite(r) and np.isfinite(hi):
                        boot.setdefault((scenario,key,ref),[]).append((k,r,b))
                if scenario in ("native","down20","down50"):
                    for j,patient in enumerate(names):
                        origins.append((k,scenario,patient,key,int(denom[j]),*shares[:,j],x[j]))
    sc=pd.DataFrame(sc_rows,columns=["cohort","scenario","signature","patients_with_source",*SOURCES,"rho","lo","hi","grade","eligible"])
    sc.to_csv(output_dir/"cohort_grades.tsv",sep="\t",index=False)
    tr=pd.DataFrame(table,columns="cohort scenario signature reference patients rho lo hi valid_boot".split());tr.to_csv(output_dir/"tracking.tsv",sep="\t",index=False)
    pd.DataFrame(origins,columns=["cohort","scenario","patient","signature","signature_UMI",*SOURCES,"ssGSEA"]).to_csv(output_dir/"patient_sources.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    pd.DataFrame(flows,columns="cohort scenario patient cells malignant_fraction".split()).to_csv(output_dir/"patient_flow.tsv",sep="\t",index=False)
    pd.DataFrame(coverage,columns="cohort signature measured defined".split()).to_csv(output_dir/"coverage.tsv",sep="\t",index=False)
    grades=[];pooled=[]
    for (scenario,key),ds in sc[sc.scenario!="Wu_bulk"].groupby(["scenario","signature"]):
        e=ds[ds.eligible];m=e[list(SOURCES)].median().to_numpy() if len(e)>=2 else np.full(5,np.nan)
        for ref in REFS:
            rr=boot.get((scenario,key,ref),[])
            if ref=="target":rr=[a for a in rr if a[0] in e.cohort.values]
            r=lo=hi=np.nan
            if len(rr)>=2:
                r=np.mean([v for _,v,_ in rr]);lo,hi=ci(np.mean([b for _,_,b in rr],axis=0))
            pooled.append((scenario,key,ref,len(rr),r,lo,hi))
            if ref=="target":grades.append((scenario,key,len(e),*m,r,lo,hi,grade(m[0],r,hi)))
    out=pd.DataFrame(grades,columns=["scenario","signature","cohorts",*SOURCES,"rho","lo","hi","grade"]).join(META[["family","cell_type","target"]].rename(columns={"target":"target_lineage"}),on="signature")
    out.to_csv(output_dir/"grades.tsv",sep="\t",index=False)
    pd.DataFrame(pooled,columns="scenario signature reference cohorts rho lo hi".split()).to_csv(output_dir/"pooled_tracking.tsv",sep="\t",index=False)
    native=out[out.scenario=="native"];xc=native[native.family=="xCell"]
    xc.groupby("cell_type").agg(signatures=("grade","size"),A=("grade",lambda g:(g=="A").sum()),B=("grade",lambda g:(g=="B").sum()),C=("grade",lambda g:(g=="C").sum()),NR=("grade",lambda g:(g=="NR").sum()),median_target=("target","median"),median_rho=("rho","median")).to_csv(output_dir/"xCell_types.tsv",sep="\t")
    pairs=[]
    for frac in ("20","50"):
        a=out[out.scenario=="matched"+frac].set_index("signature")
        b=out[out.scenario=="down"+frac].set_index("signature")
        for key in a.index:pairs.append((frac,key,a.at[key,"grade"],b.at[key,"grade"]))
    pd.DataFrame(pairs,columns="percent signature matched_native downsampled".split()).to_csv(output_dir/"grade_transitions.tsv",sep="\t",index=False)
if __name__=="__main__":analyze()
