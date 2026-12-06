"""Independently verify decision counts, patient tracking, and gene coexpression."""
import json
import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr
from r05_p1 import META,SETS,REFS,OUT,COHORTS
from r05_p3 import PANELS
from r05_metadata import ROOT,RAW,R5,WORK
from three_cohort_common import map_matrix
from r04_common import CORE
P3=ROOT/"Results/round05/P3";BASE=OUT.parent

def direct_scores(x,genes):
    # Equivalent ssGSEA area via mean positions of hits and misses in the ranked library.
    ranks=pd.DataFrame(x,index=genes).rank(axis=0).to_numpy()
    result=[]
    for gs in SETS.values():
        hit=np.isin(genes,gs)
        if hit.sum()<.8*len(gs):result.append(np.full(x.shape[1],np.nan));continue
        pos=ranks[hit];result.append(np.average(pos,axis=0,weights=pos**.25)-ranks[~hit].mean(axis=0))
    return np.asarray(result)

def interval_checks(src,cohort,grades):
    keys=["Bindea_S1|T cells","Bindea_S1|B cells","Bindea_S1|pDC","Bindea_S1|Th2 cells",
          "Charoentong_S6|Plasmacytoid dendritic cell"]
    errors=[]
    for key in keys:
        reps=[]
        for i,k in enumerate(COHORTS):
            eligible=cohort[(cohort.scenario=="native")&(cohort.signature==key)&(cohort.cohort==k)].eligible.item()
            if not eligible:continue
            q=pd.read_csv(R5/(k+"_cells.tsv"),sep="\t",index_col=0).iloc[:,:8]
            d=src[(src.cohort==k)&(src.signature==key)].dropna(subset=["target","ssGSEA"]).set_index("patient")
            ref=(q[META.at[key,"target"]]/q.sum(axis=1)).reindex(d.index)
            xy=np.column_stack([d.ssGSEA,ref])
            idx=np.random.default_rng(9052026+i).integers(len(xy),size=(1000,len(xy)))
            z=rankdata(xy[idx],axis=1);z-=z.mean(axis=1,keepdims=True)
            with np.errstate(invalid="ignore"):
                reps.append((z[:,:,0]*z[:,:,1]).sum(axis=1)/np.sqrt((z[:,:,0]**2).sum(axis=1)*(z[:,:,1]**2).sum(axis=1)))
        limits=np.nanpercentile(np.mean(reps,axis=0),[2.5,97.5])
        errors.extend(abs(limits-grades.loc[key,["lo","hi"]].values.astype(float)))
    assert max(errors)<1e-12
    return len(keys)

def main():
    src=pd.read_csv(OUT/"patient_sources.tsv.gz",sep="\t").query("scenario=='native'")
    cohort=pd.read_csv(OUT/"cohort_grades.tsv",sep="\t")
    tracks=pd.read_csv(OUT/"tracking.tsv",sep="\t")
    benchmark={(r.cohort,r.scenario,r.signature,r.reference):r.rho for r in tracks.itertuples()}
    assert len(benchmark)==len(tracks)
    grades=pd.read_csv(OUT/"grades.tsv",sep="\t").query("scenario=='native'").set_index("signature")
    origins=[];errors=[];bulk_rows=[];issues=[]
    for k in COHORTS:
        z=np.load(R5/(k+"_groups.npz"));genes=z["genes"];pts=z["pts"];cube=z["cube"][:8];allx=cube.sum(0)
        q=pd.read_csv(R5/(k+"_cells.tsv"),sep="\t",index_col=0).loc[pts].iloc[:,:8];ncell=q.sum(axis=1);native=src[src.cohort.eq(k)]
        per=native.pivot(index="signature",columns="patient",values="ssGSEA").loc[META.index,pts]
        e=direct_scores(np.log2(1+allx),genes);np.testing.assert_allclose(e,per.values,atol=3e-9,rtol=1e-10)
        for g in META.target.unique():
            if g in q and q[g].sum():
                for key,d in native[native.signature.isin(META.index[META.target==g])].groupby("signature"):
                    d=d.set_index("patient").loc[pts];mask=np.isin(genes,SETS[key])
                    if mask.sum()<.8*len(SETS[key]):continue
                    total=allx[mask].sum(0);part=cube[list(q.columns).index(g),mask,:].sum(0)
                    np.testing.assert_array_equal(total,d.signature_UMI)
                    np.testing.assert_allclose(d.target,np.divide(part,total,out=np.full(len(pts),np.nan),where=total>0),atol=1e-12,equal_nan=True)
                    ok=d.ssGSEA.notna()&d.target.notna()
                    if ok.sum()>=5 and d.ssGSEA[ok].nunique()>1 and q[g][ok].div(ncell[ok]).nunique()>1:
                        r=spearmanr(d.ssGSEA[ok],q[g][ok]/ncell[ok]).statistic
                        want=benchmark[k,"native",key,"target"]
                        errors.append(abs(r-want))
                        if errors[-1]>1e-10:issues.append((k,key,"native",r,want))
                    origins.append(1)
        if k=="breast":
            mat=pd.read_csv(next((RAW/"GSE176078").glob("*bulkRNA*")),sep="\t",index_col=0)
            mapped=map_matrix(mat);b=direct_scores(mapped.to_numpy(),mapped.index.to_numpy());ids=mat.columns
            md=pd.read_csv(ROOT/"Results/round04/T4/breast_scores_refs.tsv",sep="\t",index_col=0)
            scores=pd.DataFrame(b,index=META.index,columns=ids)
            scores.to_csv(OUT/"Wu_real_bulk_scores.tsv.gz",sep="\t",compression={"method":"gzip","mtime":0})
            for key in SETS:
                tgt=META.at[key,"target"]
                ys=[q[tgt]/ncell if tgt in q and q[tgt].sum()>0 else pd.Series(np.nan,index=pts),q.MAL/ncell,md.malignant_E2F,q.SV/ncell]
                for j,(ref,y) in enumerate(zip(REFS,ys)):
                    if ref=="target":
                        valid=src[(src.cohort=="breast")&(src.signature==key)].set_index("patient").signature_UMI.reindex(ids)>0
                        y=y.reindex(ids).where(valid)
                    for mode,x in [("paired_pseudobulk",per.loc[key]),("real_bulk",scores.loc[key])]:
                        d=pd.concat([x.reindex(ids),y.reindex(ids)],axis=1).dropna()
                        r=spearmanr(d.iloc[:,0],d.iloc[:,1]).statistic if len(d)>=5 and min(d.nunique())>1 else np.nan
                        bulk_rows.append((key,ref,mode,len(d),r))
                        if mode=="real_bulk" and np.isfinite(r):
                            want=benchmark[k,"Wu_bulk",key,ref]
                            if np.isfinite(want):
                                errors.append(abs(r-want))
                                if errors[-1]>1e-10:issues.append((k,key,ref,r,want))
    assert max(errors)<1e-11,(len(issues),sorted(issues,key=lambda t:-abs(t[-1]-t[-2]))[:6])
    pd.DataFrame(bulk_rows,columns="signature reference assay patients rho".split()).to_csv(OUT/"Wu_matched24.tsv",sep="\t",index=False)
    by=cohort[cohort.scenario.eq("native")&cohort.eligible].groupby("signature").agg(n=("rho","size"),source=("target","median"),rho=("rho","mean"))
    valid=grades.grade.ne("NR");ix=grades.index[valid]
    np.testing.assert_allclose(by.loc[ix,"source"],grades.loc[ix,"target"]);np.testing.assert_allclose(by.loc[ix,"rho"],grades.loc[ix,"rho"])
    outcome=np.where((by.loc[ix,"source"]>=.5)&(by.loc[ix,"rho"]>=.5),"A",np.where((by.loc[ix,"source"]<.2)|((by.loc[ix,"rho"]<.2)&(grades.loc[ix,"hi"]<.5)),"C","B"))
    assert np.array_equal(outcome,grades.loc[ix,"grade"])
    # Deduplicate identical Bindea/PanImmune member lists; give xCell cell types equal weight within family.
    bindea={frozenset(gs) for k,gs in SETS.items() if k.startswith("Bindea_S1|")}
    kept=grades.loc[[k for k in ix if not (k.startswith("PanImmune|") and frozenset(SETS[k]) in bindea)]].copy()
    xc=grades[(grades.family=="xCell")&valid].assign(is_C=lambda d:d.grade=="C")
    p3=pd.read_csv(P3/"genome_rho.tsv.gz",sep="\t");published=pd.read_csv(P3/"by_cancer.tsv",sep="\t").set_index(["cancer","panel"])
    checkrho=0;max_rhoerr=0;max_R2=0
    for k,d in p3.groupby("cancer"):
        raw=np.load(WORK/"pan"/(k+".npz"));genes=raw["genes"];x=np.log2(1+raw["x"]);z=pd.DataFrame(x,index=genes).rank(axis=0).to_numpy()
        indexed=d.set_index("gene")
        for name,gs in PANELS.items():
            if name!="E2F_TARGETS":
                cols=d[[name,"E2F_TARGETS"]].dropna();m,v=np.polyfit(cols.iloc[:,0],cols.iloc[:,1],1)
                resid=cols.iloc[:,1]-m*cols.iloc[:,0]-v;R2=1-(resid**2).sum()/((cols.iloc[:,1]-cols.iloc[:,1].mean())**2).sum()
                max_R2=max(max_R2,abs(R2-published.at[(k,name),"R2"]))
                to=d.sort_values([name,"gene"],ascending=[False,True]).iloc[:100]
                assert to.GO_cycle.sum()==published.at[(k,name),"top100_GO"]
            hit=np.isin(genes,gs);sample=np.r_[np.flatnonzero(hit)[:2],np.flatnonzero(~hit)[20:22]]
            for ix0 in sample:
                h=hit.copy();h[ix0]=False;pos=z[h];score=np.average(pos,axis=0,weights=pos**.25)-z[~h].mean(axis=0)
                if np.ptp(x[ix0])>0:
                    value=spearmanr(x[ix0],score).statistic;old=indexed.at[genes[ix0],name]
                    if abs(value-old)>max_rhoerr:
                        max_rhoerr=abs(value-old);detail=(k,name,genes[ix0],value,old)
                    checkrho+=1
    assert max_R2<1e-10 and max_rhoerr<1e-10,(max_R2,max_rhoerr,detail)
    pc=cohort.query("scenario=='native' and signature in ['Bindea_S1|B cells','Bindea_S1|T cells']").pivot(index="cohort",columns="signature",values="grade")
    decision={"positive_control_joint_A":pc.index[(pc=="A").all(axis=1)].tolist(),"grade_counts":grades.grade.value_counts().to_dict(),"C_fraction":float((outcome=="C").mean()),"families_with_C":sorted(grades[grades.grade=="C"].family.unique()),"remove_duplicate_PanImmune":{"n":len(kept),"C":int((kept.grade=="C").sum())},"xCell_equal_type_C_fraction":xc.groupby("cell_type").is_C.mean().mean()}
    decision["gate1"]=len(decision["positive_control_joint_A"])>=3;decision["gate2"]=decision["C_fraction"]>=.3 and len(decision["families_with_C"])>=2
    (OUT/"decision.json").write_text(json.dumps(decision,indent=2)+"\n")
    record={"independent_cohort_signature_source_checks":len(origins),"correlations_independently_checked":len(errors),"max_tracking_rho_error":max(errors),"independent_native_ssGSEA_signatures_per_cohort":len(SETS),"P3_R2_via_linear_regression":len(published),"P3_largest_R2_error":max_R2,"P3_independently_recomputed_gene_correlations":checkrho,"P3_largest_gene_rho_error":max_rhoerr}
    record["independent_pooled_bootstrap_CI_checks"]=interval_checks(src,cohort,grades)
    (BASE/"verification.json").write_text(json.dumps(record,indent=2)+"\n");print(record)
if __name__=="__main__":main()
