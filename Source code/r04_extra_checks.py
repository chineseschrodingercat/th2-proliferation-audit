import json
import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components
from r04_common import *
from r04_sources import sets_info,paired_diff
from three_cohort_common import rho
def main():
    t1=OUT/"T1";t3=OUT/"T3";t4=OUT/"T4"
    joined=[]
    for f in sorted((WORK/"pan").glob("*_clinical.tsv")):
        cancer=f.name.split("_")[0];clinical=pd.read_csv(f,sep="\t",index_col=0)
        for method in ["ssGSEA","centered"]:
            scores=pd.read_csv(f.parent/f"{cancer}_{method}_scores.tsv",sep="\t",index_col=0)
            joined.append(clinical.join(scores,validate="one_to_one").assign(cancer=cancer,method=method))
    pd.concat(joined).to_csv(t1/"patient_scores_endpoints.tsv.gz",sep="\t",index_label="patient",
                              compression={"method":"gzip","mtime":0})
    ir=pd.read_csv(t1/"all_fits_influence.tsv",sep="\t")
    tables=[]
    for method,d in ir.groupby("method"):
        for name,sub in [("all_eligible",d),("boot_eligible",d[d.boot>=900]),("all_PFI",d[d.endpoint=="PFI"])]:
            tables.append(dict(method=method,group=name,**re_meta(sub.delta,sub.sandwich_se)))
    pd.DataFrame(tables).to_csv(t1/"all_estimable_meta_sensitivity.tsv",sep="\t",index=False)
    ms=pd.read_csv(t1/"paired_bootstrap.tsv",sep="\t").dropna(subset=["se"])
    leave=[]
    for method,d in ms.groupby("method"):
        for k in d.cancer:
            s=d[d.cancer!=k];leave.append(dict(method=method,omit=k,**re_meta(s.delta,s.se)))
    pd.DataFrame(leave).to_csv(t1/"leave_one_cancer_out.tsv",sep="\t",index=False)
    fam=family_sets();info,tagged=sets_info(fam)
    member=pd.DataFrame([(k,g,g in tagged,g in P["Th2_candidate8"]) for k,v in fam.items() for g in v],columns=["signature","approved","cycle_or_candidate","candidate8"])
    member.to_csv(t3/"members.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    genes=sorted(set(member.approved));m,_=design(genes,fam);tag=m[:,[s in tagged for s in genes]]
    counts=(m@m.T).toarray().astype(int);size=counts.diagonal()
    graph=((tag@tag.T).toarray()>0)|((counts==size[:,None])&(counts==size[None,:])&(counts>0))
    _,components=connected_components(sparse.csr_matrix(graph),directed=False)
    comp=pd.DataFrame({"signature":list(fam),"all_sources_component":components+1})
    comp.to_csv(t3/"all_source_identity.tsv",sep="\t",index=False)
    assert comp.set_index("signature").loc["Bindea_S1|Th2 cells"].iloc[0]==comp.set_index("signature").loc["Charoentong_S6|Type 2 T helper cell"].iloc[0]
    d=pd.read_csv(t3/"patient_sources.tsv.gz",sep="\t").query("signature=='Th2_full'").copy()
    kidney=pd.read_csv(ROOT/"Results/renal_cell_sources/panel_sources.tsv",sep="\t")
    kidney=kidney.query("panel=='Th2_full' and group=='Unassigned'").set_index("patient")
    breast=pd.read_csv(ROOT/"Results/three_cohorts/Wu/source_fractions.tsv",sep="\t").query("panel=='Th2_full' and group=='NK_NKT'").set_index("sample")
    d["ambiguous_UMI"]=0
    for cohort,table,col in [("renal",kidney,"panel_UMI"),("breast",breast,"panel_UMI")]:
        mask=d.cohort.eq(cohort);val=d.loc[mask,"patient"].map(table[col]); assert val.notna().all()
        d.loc[mask,"ambiguous_UMI"]=val.values
    d["nonT_fraction"]=1-d.T_fraction
    d["conservative_nonT"]=1-(d.T_UMI+d.ambiguous_UMI)/d.total_UMI
    assert d.conservative_nonT.between(0,1).all()
    d.to_csv(t4/"Th2_nonT_by_patient.tsv",sep="\t",index=False)
    d.groupby("cohort").agg(n=("patient","size"),median=("nonT_fraction","median"),n_ge80=("nonT_fraction",lambda s:s.ge(.8).sum()),n_gt50=("nonT_fraction",lambda s:s.gt(.5).sum()),
        conservative_median=("conservative_nonT","median"),conservative_ge80=("conservative_nonT",lambda s:s.ge(.8).sum())).to_csv(t4/"Th2_nonT_summary.tsv",sep="\t")
    lung=pd.read_csv(t4/"LUAD_scores_refs.tsv",sep="\t").merge(pd.read_csv(t4/"LUAD_patient_qc.tsv",sep="\t"),on="patient")
    s=lung[lung.malignant>=20]
    pd.DataFrame([dict(panel=panel,**paired_diff(s,panel,"malignant_E2F","CD4_fraction")) for panel in list(CORE)[:3]]).to_csv(t4/"LUAD_atleast20_malignant.tsv",sep="\t",index=False)
    # As specified in the archived programme, compile (not pool) the separate releases.
    b=OUT/"signed_sensitivity/T1/by_cancer"
    if len(list(b.glob("*_meta.tsv")))==8:
        m=pd.read_csv(t1/"paired_bootstrap.tsv",sep="\t")
        f=pd.read_csv(t1/"Cox_models.tsv",sep="\t")
        new=pd.concat([pd.read_csv(p,sep="\t") for p in sorted(b.glob("*_meta.tsv"))])
        ff=pd.concat([pd.read_csv(p,sep="\t") for p in sorted(b.glob("*_fits.tsv"))])
        m=pd.concat([m[~m.cancer.isin(new.cancer)],new]); f=pd.concat([f[~f.cancer.isin(ff.cancer)],ff])
        records=[]
        for meth,sub in m.groupby("method"):
            dat=f[(f.method==meth)&f.adjusted&(f.status=="ok")]
            a=dat[dat.model.eq("Th2_full")&dat.lo.gt(1)]
            rem=dat[dat.model.eq("Th2_remaining")&dat.cancer.isin(a.cancer)]
            hits=rem[(rem.lo<=1)|(rem.HR<1)]
            records.append(dict(method=meth,A=len(a),residual_rule=len(hits),**re_meta(sub.delta,sub.se)))
        pd.DataFrame(records).to_csv(t1/"signed_input_gate_sensitivity.tsv",sep="\t",index=False)
    neo=pd.read_csv(OUT/"T5/Neo_pairs.tsv",sep="\t").query("method=='ssGSEA'")
    common=set(neo.query("panel=='Th2_full' and eligible").patient)
    neo[neo.patient.isin(common)].groupby("panel").agg(n=("delta","size"),strict_pairs=("eligible","sum"),
        mean_change=("delta","mean"),median_change=("delta","median")).to_csv(OUT/"T5/Neo_common_fullset_pairs.tsv",sep="\t")
if __name__=="__main__":main()

