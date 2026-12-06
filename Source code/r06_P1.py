"""Patient-level ten-cancer audit, with prespecified new-six and original-four summaries."""
import json
import numpy as np
import pandas as pd
from r05_p1 import analyze,SETS
from r06_inputs import ROOT,WORK,OUT,PROTOCOL,COHORTS,aggregate,verify_lock

def summarize(names, platform_sensitivity=False):
    previous=ROOT/"Results/round05/P1";dest=OUT/"P1"
    files={"original4":previous,"new6":dest/"new6","all10":dest/"all10"}
    if platform_sensitivity:
        for scope in ("new_whole_cell","all_whole_cell"):files[scope]=dest/scope
    levels={};data=[];controls=[];family=[];transition=[];sensitivity=[]
    refnames=["Bindea_S1|T cells","Bindea_S1|B cells"]
    duplicated={frozenset(gs) for k,gs in SETS.items() if k.startswith("Bindea_S1|")}
    for scope,path in files.items():
        whole=pd.read_csv(path/"grades.tsv",sep="\t");g=whole[whole.scenario.eq("native")].copy()
        levels[scope]=g.set_index("signature").grade
        assert len(g)==len(SETS)
        val=g[g.grade.ne("NR")];c=val[val.grade.eq("C")]
        sub=val[~val.signature.map(lambda k:k.startswith("PanImmune|") and frozenset(SETS[k]) in duplicated)]
        xc=val[val.family.eq("xCell")].copy();xc["C"]=xc.grade.eq("C")
        co=pd.read_csv(path/"cohort_grades.tsv",sep="\t");co=co[co.scenario.eq("native") & co.signature.isin(refnames)]
        for cancer,x in co.groupby("cohort"):
            x=x.set_index("signature")
            controls.append((scope,cancer,*[x.at[n,j] for n in refnames for j in ["target","rho","grade"]],(x.grade=="A").all()))
        joint=sum(v[-1] for v in controls if v[0]==scope)
        data.append(dict(scope=scope,cancers=co.cohort.nunique(),total=len(g),estimable=len(val),A=(g.grade=="A").sum(),B=(g.grade=="B").sum(),C=len(c),NR=(g.grade=="NR").sum(),C_fraction=len(c)/len(val),
                         C_families=c.family.nunique(),C_target_below20=(c.target<.2).sum(),C_weak_tracking=((c.rho<.2)&(c.hi<.5)).sum(),C_rho_ge50=(c.rho>=.5).sum(),joint_controls_A=joint,
                         C_n_exact_dedup=(sub.grade=="C").sum(),N_exact_dedup=len(sub),xCell_equal_type_C=xc.groupby("cell_type").C.mean().mean()))
        for f,x in g.groupby("family"):
            q=x.grade.value_counts();n=len(x)-q.get("NR",0)
            family.append((scope,f,len(x),n,*[q.get(a,0) for a in ["A","B","C","NR"]],q.get("C",0)/n if n else np.nan))
        dr=pd.read_csv(path/"grade_transitions.tsv",sep="\t")
        for pct,v in dr.groupby("percent"):
            ok=v[(v.matched_native!="NR")&(v.downsampled!="NR")]
            sensitivity.append((scope,pct,len(ok),(ok.matched_native!=ok.downsampled).sum(),(ok.matched_native=="C").sum(),(ok.downsampled=="C").sum()))
    pd.DataFrame(data).to_csv(dest/"scope_decisions.tsv",sep="\t",index=False)
    pd.DataFrame(controls,columns="scope cancer panT_source panT_rho panT_grade B_source B_rho B_grade joint_A".split()).to_csv(dest/"positive_controls.tsv",sep="\t",index=False)
    pd.DataFrame(family,columns="scope family total estimable A B C NR C_fraction".split()).to_csv(dest/"family_summary.tsv",sep="\t",index=False)
    pd.DataFrame(sensitivity,columns="scope percent comparable changed native_C downsampled_C".split()).to_csv(dest/"capture_sensitivity.tsv",sep="\t",index=False)
    paired=pd.DataFrame(levels);paired.to_csv(dest/"signature_replication.tsv",sep="\t")
    for k in ["new6","all10"]:
        for (a,b),n in paired.groupby(["original4",k]).size().items():transition.append((k,a,b,n))
    pd.DataFrame(transition,columns="comparison original_grade comparison_grade signatures".split()).to_csv(dest/"grade_replication_counts.tsv",sep="\t",index=False)

def run():
    rec=verify_lock(PROTOCOL/"r06_cohorts_lock.json")
    names=tuple(rec["new_cancers"]);assert len(set(names))==6 and not set(names)&set(COHORTS)
    rows=[aggregate(k) for k in names]
    dest=OUT/"P1";dest.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(rows).to_csv(dest/"new_cohort_qc.tsv",sep="\t",index=False)
    inputs={k:WORK/"groups" for k in names};allnames=tuple(COHORTS)+names
    runs=[("new6",names),("all10",allnames)]
    nuclear=set(rec.get("nuclear_cohorts",[]))
    if nuclear:
        assert nuclear<=set(names)
        runs.extend([("new_whole_cell",tuple(k for k in names if k not in nuclear)),
                     ("all_whole_cell",tuple(k for k in allnames if k not in nuclear))])
    for subset,keys in runs:
        analyze(keys,dest/subset,inputs,allnames)
    summarize(names,bool(nuclear))
if __name__=="__main__":run()
