"""Independent patient rank correlations, source fractions, decisions and held-out checks."""
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr,rankdata,ttest_1samp
from r05_p1 import META,SETS
from r06_inputs import ROOT,WORK,OUT,PROTOCOL,COHORTS,R5
from r06_P2 import load_panels,compose,OLD,depmap

def same(a,b,tol=1e-10):
    np.testing.assert_allclose(a,b,rtol=tol,atol=tol,equal_nan=True)

def verify_P1():
    dest=OUT/"P1";names=tuple(json.loads((PROTOCOL/"r06_cohorts_lock.json").read_bytes())["new_cancers"])
    tr=pd.read_csv(dest/"all10/tracking.tsv",sep="\t")
    old=pd.read_csv(ROOT/"Results/round05/P1/tracking.tsv",sep="\t")
    cmp=tr[tr.cohort.isin(COHORTS)].reset_index(drop=True)
    pd.testing.assert_frame_equal(cmp,old,check_exact=False,rtol=1e-12,atol=1e-12)
    src=pd.read_csv(dest/"all10/patient_sources.tsv.gz",sep="\t");src=src[src.scenario=="native"]
    keys=["Bindea_S1|B cells","Bindea_S1|T cells","Bindea_S1|Th2 cells","Bindea_S1|pDC","Charoentong_S6|Plasmacytoid dendritic cell"]
    byco=pd.read_csv(dest/"all10/cohort_grades.tsv",sep="\t")
    expected=tr[(tr.scenario=="native")&(tr.reference=="target")].set_index(["cohort","signature"]).rho.to_dict()
    mapping=META.target.to_dict();records=[];boot={};n_src=0;n_corr=0
    for i,k in enumerate((*COHORTS,*names)):
        path=(WORK/"groups") if k in names else R5
        with np.load(path/(k+"_groups.npz")) as z:genes,pts,cube=z["genes"],z["pts"],z["cube"][:8]
        q=pd.read_csv(path/(k+"_cells.tsv"),sep="\t",index_col=0,dtype={"patient":str}).loc[pts].iloc[:,:8]
        total=q.sum(1)
        for key,d in src[src.cohort.eq(k)].groupby("signature"):
            target=mapping[key]
            if target not in q or q[target].sum()==0:continue
            # Input identifiers may consist entirely of digits; align cell and score IDs explicitly as strings.
            d=d.copy();d["patient"]=d.patient.astype(str);d=d.set_index("patient").loc[pts]
            ix=np.isin(genes,SETS[key]);where=list(q.columns).index(target)
            if ix.sum()<.8*len(SETS[key]):continue
            a=cube[:,ix,:].sum(axis=(0,1));b=cube[where,ix,:].sum(0)
            np.testing.assert_array_equal(d.signature_UMI,a)
            same(d.target,np.divide(b,a,out=np.full(len(pts),np.nan),where=a>0))
            n_src+=1
            valid=d.ssGSEA.notna()&(a>0);yy=(q[target]/total)[valid];xx=d.ssGSEA[valid]
            if len(xx)>=5 and xx.nunique()>1 and yy.nunique()>1:
                rho=spearmanr(xx,yy).statistic;same(rho,expected[k,key]);n_corr+=1
                if key in keys:
                    xy=np.column_stack([xx,yy]);ixb=np.random.default_rng(9052026+i).integers(len(xy),size=(1000,len(xy)))
                    z=rankdata(xy[ixb],axis=1);z-=z.mean(1,keepdims=True)
                    with np.errstate(invalid="ignore"):
                        bs=np.sum(z[:,:,0]*z[:,:,1],axis=1)/np.sqrt(np.sum(z[:,:,0]**2,axis=1)*np.sum(z[:,:,1]**2,axis=1))
                    if np.isfinite(bs).sum()>=900:boot[k,key]=bs
    for scope,selected in [("all10",tuple(COHORTS)+names),("new6",names)]:
        grades=pd.read_csv(dest/scope/"grades.tsv",sep="\t");g=grades[grades.scenario=="native"].set_index("signature")
        subset=byco[(byco.scenario=="native") & byco.eligible & byco.cohort.isin(selected)]
        for key,d in subset.groupby("signature"):
            if len(d)<2:continue
            source=float(np.median(d.target));corr=float(np.mean(d.rho));row=g.loc[key]
            same([row.target,row.rho],[source,corr])
            cat="NR" if not np.isfinite(row.hi) else "A" if source>=.5 and corr>=.5 else "C" if source<.2 or (corr<.2 and row.hi<.5) else "B"
            assert cat==row.grade
            if key in keys:
                rep=[boot[k,key] for k in selected if (k,key) in boot]
                assert len(rep)==len(d)
                avg=np.mean(rep,axis=0);CI=np.nanquantile(avg,[.025,.975]) if np.isfinite(avg).sum()>=900 else np.full(2,np.nan)
                same([row.lo,row.hi],CI);records.append((scope,key))
    return {"cohort_signature_sources":n_src,"independent_native_patient_correlations":n_corr,"original_four_tracking_rows_reproduced":len(old),"independent_pooled_CIs":len(records)}

def verify_P2():
    sets,meta=load_panels();panels,design,common=compose(sets,meta)
    dest=OUT/"P2";tab=pd.read_csv(dest/"cohort_measures.tsv.gz",sep="\t")
    ss=pd.read_csv(dest/"signature_endpoints.tsv",sep="\t")
    chosen=ss[(ss.version=="whole")&(ss.ref_analysis=="chosen")].set_index("signature")
    base=tab[(tab.version=="whole")&tab.chosen]
    for k,d in base.groupby("signature"):
        q=d.loc[d.domain=="TCGA","rho"].dropna();s=d.loc[d.domain=="DepMap","rho"].dropna()
        same(chosen.at[k,"tcga"],np.median(q) if len(q)>=25 else np.nan)
        same(chosen.at[k,"depmap"],np.median(s) if len(s)>=10 else np.nan)
    critical=list(meta.index[meta.primary])
    for family,df in meta.groupby("family"):critical.extend(list(df.index[:2]))
    critical=list(dict.fromkeys(critical));checks=[]
    targets=design[(design.version=="whole")&design.chosen].set_index("signature")
    def evaluate(domain,cohort,X):
        genes=X.index.to_numpy();ranks=X.rank(axis=0).to_numpy()
        def independent(gs):
            hit=np.isin(genes,gs)
            if not hit.any() or hit.sum()<.8*len(gs):return None
            pos=ranks[hit,:];return np.average(pos,axis=0,weights=pos**.25)-ranks[~hit,:].mean(0)
        want=base[(base.domain==domain)&(base.cohort==cohort)].set_index("signature").rho
        for key in critical:
            row=targets.loc[key];a=independent(panels[row.score_key]);b=independent(panels[row.ref_key])
            if a is not None and b is not None:
                r=spearmanr(a,b).statistic;same(want.at[key],r);checks.append(r)
    for name in ["BRCA","KIRC"]:
        with np.load(OLD/"pan"/(name+".npz")) as z:evaluate("TCGA",name,pd.DataFrame(np.log2(1+z["x"]),index=z["genes"]))
    dx,lineages=depmap()
    for name in ["Breast","Lung"]:
        ids=lineages.index[lineages.eq(name)];assert len(ids)>=5
        evaluate("DepMap",name,dx[ids])
    pairs=pd.read_csv(dest/"paired_contrasts.tsv",sep="\t")
    p=pairs[(pairs.version=="whole")&(pairs.ref_analysis=="chosen")&pairs.primary]
    for row in p.itertuples():same(row.tcga_delta,chosen.at[row.activated,"tcga"]-chosen.at[row.resting,"tcga"])
    summary=pd.read_csv(dest/"cluster_comparison.tsv",sep="\t")
    obs=summary[(summary.population=="primary")&(summary.version=="whole")&(summary.ref_analysis=="chosen")&(summary.endpoint=="tcga_delta")].iloc[0]
    src=p.groupby("cluster").tcga_delta.mean().dropna();assert len(src)==obs.clusters;same(src.mean(),obs.estimate)
    # Rebuild each finite C7 contrast from the two arm rows and independently obtain a t interval.
    for (ver,ref),sub in ss.groupby(["version","ref_analysis"]):
        by=sub.set_index("signature")
        paired_c7=meta[meta.family.str.contains("C7|ImmuneSig",case=False,regex=True)&meta.pair_id.ne("")]
        for endpoint,column in [("tcga_delta","tcga"),("depmap_delta","depmap"),("GO_delta","GO_fraction")]:
            diffs={}
            for _,a in paired_c7.groupby("pair_id"):
                act=a.index[a.exposure=="activated"].item();rest=a.index[a.exposure=="resting"].item()
                diffs.setdefault(a.cluster.iloc[0],[]).append(by.at[act,column]-by.at[rest,column])
            mu=np.array([np.nanmean(v) for v in diffs.values()]);mu=mu[np.isfinite(mu)]
            result=summary[(summary.version==ver)&(summary.ref_analysis==ref)&(summary.endpoint==endpoint)&(summary.population=="C7_contrast_sensitivity")].iloc[0]
            interval=ttest_1samp(mu,0).confidence_interval(.95)
            same([mu.mean(),interval.low,interval.high],[result.estimate,result.lower95,result.upper95])
    checked=0
    for path in sorted((OLD/"pan").glob("*.npz")):
        with np.load(path) as z:background=set(z["genes"])
        d=base[(base.domain=="TCGA")&(base.cohort==path.stem)].set_index("signature")
        for k in meta.index[meta.primary]:
            assert int(d.at[k,"measured"])==len(background.intersection(sets[k]));checked+=1
    for k in meta.index[meta.primary]:
        rows=base[(base.domain=="DepMap")&(base.signature==k)]
        assert (rows.measured==len(set(dx.index).intersection(sets[k]))).all();checked+=len(rows)
    diag=pd.read_csv(dest/"coverage_diagnostic/cohort_rho.tsv",sep="\t")
    diagmed=pd.read_csv(dest/"coverage_diagnostic/signature_medians.tsv",sep="\t").set_index("signature")
    for (k,domain),d in diag.groupby(["signature","domain"]):same(np.median(d.rho),diagmed.at[k,domain])
    return {"independent_dataset_signature_ssGSEA_and_rho":len(checks),"independent_signature_endpoint_medians":len(chosen)*2,"primary_pair_records_checked":len(p),"endpoint_estimable_source_clusters":len(src),"independent_DICE_coverage_checks":checked}

if __name__=="__main__":
    results={"ten_cancer":verify_P1(),"P2":verify_P2()}
    (OUT/"verification.json").write_text(json.dumps(results,indent=2)+"\n")
    print(results)
