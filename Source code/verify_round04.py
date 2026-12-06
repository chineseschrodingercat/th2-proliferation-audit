"""Independent numerical checks for each of T1--T5."""
import json
import numpy as np
import pandas as pd
from scipy import optimize, stats
from r04_common import *

def std(x):return (x-x.mean())/x.std(ddof=1)

def efron_beta(time, event, design_matrix):
    """Maximize the Efron partial log likelihood with independently constructed risk sets."""
    order=np.argsort(-time.to_numpy(),kind="stable")
    tt=time.to_numpy()[order]
    ev=event.to_numpy()[order].astype(bool)
    x=design_matrix.to_numpy(dtype=float)[order]
    x-=x.mean(axis=0)
    starts=np.r_[0,np.flatnonzero(np.diff(tt))+1]
    ends=np.r_[starts[1:]-1,len(x)-1]
    counts=np.add.reduceat(ev.astype(int),starts)
    active=counts>0
    group=np.repeat(np.flatnonzero(active),counts[active])
    tie=np.concatenate([np.arange(n)/n for n in counts[active]])
    observed=x[ev].sum(axis=0)
    def objective(b):
        linear=x@b
        shift=linear.max()
        weights=np.exp(linear-shift)
        risk=np.cumsum(weights)[ends][group]
        weighted_x=weights[:,None]*x
        risk_x=np.cumsum(weighted_x,axis=0)[ends][group]
        deaths=np.add.reduceat(weights*ev,starts)[group]
        deaths_x=np.add.reduceat(weighted_x*ev[:,None],starts,axis=0)[group]
        denom=risk-tie*deaths
        return np.sum(np.log(denom)+shift)-observed@b, ((risk_x-tie[:,None]*deaths_x)/denom[:,None]).sum(axis=0)-observed
    result=optimize.minimize(objective,np.zeros(x.shape[1]),method="BFGS",jac=True,options={"gtol":1e-9})
    assert np.max(np.abs(result.jac))<2e-5, result.message
    return result.x[0]

def main():
    t1=OUT/"T1";t2=OUT/"T2";t3=OUT/"T3";t4=OUT/"T4";t5=OUT/"T5";res={}
    g=pd.read_csv(t1/"gate_by_cancer.tsv",sep="\t").query("method=='ssGSEA'")
    errors=[]
    for r in g[g.full_status.eq("ok")&g.rest_status.eq("ok")].itertuples():
        c=WORK/"pan";s=pd.read_csv(c/f"{r.cancer}_ssGSEA_scores.tsv",sep="\t",index_col=0)
        d=s.join(pd.read_csv(c/f"{r.cancer}_clinical.tsv",sep="\t",index_col=0)).dropna(subset=["age","event","time"]+(["stage"] if r.stage_used else []))
        d=d[d.age.between(0,120,inclusive="right")&d.time.gt(0)&d.event.isin([0,1])];assert len(d)==r.n
        adj=(d.age/10).to_frame()
        if r.stage_used:adj=pd.concat([adj,pd.get_dummies(d.stage,drop_first=True,dtype=float)],axis=1)
        for name,value in [("Th2_full",r.full_HR),("Th2_remaining",r.rest_HR)]:
            estimate=efron_beta(d.time,d.event,pd.concat([std(d[name]),adj],axis=1))
            errors.append(abs(estimate-np.log(value)))
    assert max(errors)<5e-6
    res["T1_Cox_coefficients_checked"]=len(errors);res["T1_max_Cox_beta_error"]=max(errors)
    z=g.dropna(subset=["delta","SE"]);b=z.delta.to_numpy();v=z.SE.to_numpy()**2
    def equation(tau):
        w=1/(tau+v);m=np.average(b,weights=w)
        return sum((w*(b-m))**2)-sum(w)+sum(w*w)/sum(w)
    tau=0 if equation(0)<=0 else optimize.brentq(equation,0,5)
    m=np.average(b,weights=1/(v+tau))
    ref=pd.read_csv(t1/"paired_random_effects.tsv",sep="\t").query("method=='ssGSEA' and scope=='all_estimable'").iloc[0]
    assert abs(tau-ref.tau2)<1e-6 and abs(m-ref.estimate)<1e-6
    res["independent_REML_difference"]=float(abs(m-ref.estimate))
    draws=0
    for p in (WORK/"pan").glob("*_randomsets.tsv.gz"):
        d=pd.read_csv(p,sep="\t");assert len(d)==3000
        assert all(len(set(gs.split(",")))==(26 if tag.startswith("match26") else 18) for tag,gs in zip(d.draw,d.genes) if not tag.startswith("del_"))
        assert d[d.draw.str.startswith("del_")].genes.is_unique
        draws+=len(d)
    res["random_set_draws_checked"]=draws;assert draws==99000
    pk=pd.read_csv(ROOT/"Results/renal_followup/published_cohort_scores.tsv",sep="\t")
    pk=pk[pk.pathology.str.contains("PRCC|CIMP")&pk.days.gt(0)].copy()
    x=pd.concat([std(pk.Th2_remaining).rename("score"),pd.get_dummies(pk.pathology,drop_first=True,dtype=float)],axis=1)
    beta=efron_beta(pk.days,pk.event,x)
    rf=pd.read_csv(t2/"models.tsv",sep="\t").query("group=='PRCC' and panel=='Th2_remaining' and model=='subtype'").iloc[0]
    assert abs(beta-rf.beta)<1e-8;res["PRCC_subtype_beta_error"]=float(abs(beta-rf.beta))
    fam=family_sets();counts=pd.read_csv(t3/"intersection.tsv.gz",sep="\t",index_col=0)
    assert len(fam)==len(counts)==650
    keys=list(fam);rng=np.random.default_rng(SEED)
    for i,j in rng.integers(0,len(keys),size=(2000,2)):
        a,c=keys[i],keys[j];assert counts.at[a,c]==len(set(fam[a])&set(fam[c]))
    assert not (set((t3/"independent_E2F.txt").read_text().splitlines())&set().union(*(set(v) for v in fam.values())))
    res["family_overlap_pairs_independently_checked"]=2000
    fractions=pd.read_csv(t3/"patient_sources.tsv.gz",sep="\t");assert (fractions.total_UMI>=fractions.malignant_UMI).all()
    valid=fractions[fractions.total_UMI>0]
    assert np.max(np.abs(valid.malignant_fraction-valid.malignant_UMI/valid.total_UMI))<1e-12
    rhos=pd.read_csv(t4/"paired_differences.tsv",sep="\t").dropna(subset=["delta"])
    err=[]
    for r in rhos.itertuples():
        d=pd.read_csv(t4/f"{r.cohort}_scores_refs.tsv",sep="\t")[[r.panel,r.prolif_ref,r.cell_ref]].dropna()
        diff=d.corr(method="spearman").iloc[0,1]-d.corr(method="spearman").iloc[0,2];err.append(abs(r.delta-diff))
    assert max(err)<1e-12;res["T4_paired_correlations_checked"]=len(err)
    neo=pd.read_csv(t5/"Neo_pairs.tsv",sep="\t");test=pd.read_csv(t5/"Neo_results.tsv",sep="\t")
    for r in test.itertuples():
        d=neo[(neo.panel==r.panel)&(neo.method==r.method)]
        if r.analysis=="strict":d=d[d.eligible]
        assert len(d)==r.n
        if len(d)>1:
            assert abs(stats.ttest_rel(d.after,d.before).pvalue-r.p)<1e-10
    res["Neo_valid_strict_pairs"]=test.query("method=='ssGSEA' and analysis=='strict'").set_index("panel").n.to_dict()
    third=pd.read_csv(t5/"GSE145316_scores.tsv",sep="\t");r3=pd.read_csv(t5/"GSE145316_interactions.tsv",sep="\t")
    err=[]
    for r in r3.itertuples():
        d=third[(third.panel==r.panel)&(third.method==r.method)];wt=(d.genotype=="wild type").astype(float);tr=(d.drug=="Palbociclib").astype(float)
        b0=np.linalg.lstsq(np.column_stack([np.ones(len(d)),wt,tr,wt*tr]),d.score,rcond=None)[0]
        err.append(abs(b0[3]-r.WT_minus_KO))
    assert max(err)<1e-7
    res["new_lab_RB1_interactions_checked"]=len(err)
    (OUT/"verification.json").write_text(json.dumps(res,indent=2)+"\n",encoding="utf8")
    print(res)
if __name__=="__main__":main()

