"""Independent checks for the matched samples, count denominators and primary estimates."""
import csv
import io
import json
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.duration.hazard_regression import PHReg

from definitions import ROOT, RAW
from three_cohort_common import OUT

def table(name):return pd.read_csv(OUT/name,sep="\t")
def fit(time,event,z):return float(np.exp(PHReg(time,z,status=event,ties="efron").fit().params[0]))


def main():
    refs=table("Wu/sc_patient_measurements.tsv")
    data=table("Wu/real_bulk_scores.tsv").query("method=='ssGSEA'").merge(refs,on="sample",validate="one_to_one")
    assert len(data)==24 and data.malignant_cells.gt(0).sum()==18 and data.different_library_totals.sum()==0
    wu=table("Wu/correlations.tsv")
    diff=[]
    for row in wu[wu.method=="ssGSEA"].itertuples():
        d=data[[row.panel,row.reference]].dropna()
        assert row.patients==len(d)
        diff.append(abs(spearmanr(*d.values.T).statistic-row.rho))
    src=table("Wu/source_fractions.tsv")
    for sample,sub in src.groupby("sample"):
        a=sub.pivot(index="group",columns="panel",values="panel_UMI")
        assert np.array_equal(a.Th2_full,(a.Th2_remaining+a.Th2_candidate8))
        t=sub[sub.panel=="Th2_full"]
        expected=int(refs.set_index("sample").at[sample,"matrix_umi"])
        assert int(t.group_UMI.sum())==expected
    tc=table("Sen2016/tcga_scores_endpoints.tsv").set_index("patient")
    assert len(tc)==415
    direct={}
    with tarfile.open(RAW/"Sen2016/KIRC_20150204_mafs.tar.gz") as tar:
        for m in tar:
            if not m.name.endswith(".maf.txt"):continue
            ss=csv.DictReader((l for l in io.TextIOWrapper(tar.extractfile(m),encoding="utf-8") if not l.startswith("#")),delimiter="\t")
            direct[Path(m.name).name[:12]]=len({(r["Chromosome"],r["Start_position"],r["Reference_Allele"],r["Tumor_Seq_Allele2"]) for r in ss if r["Variant_Classification"]=="Missense_Mutation"})
    assert (tc.missense==pd.Series(direct).reindex(tc.index)).all()
    sr=table("Sen2016/survival.tsv")
    v=tc.dropna(subset=["event_DSS","days_DSS","purity","E2F_TARGETS","Th2_full"])
    v=v[v.days_DSS>0]
    z=v[["Th2_full","E2F_TARGETS"]].copy();z=(z-z.mean())/z.std();z["purity"]=v.purity
    sen_hr=fit(v.days_DSS,v.event_DSS,z)
    original=sr.query("endpoint=='TCGA_CDR_DSS' and scheme=='common' and panel=='Th2_full' and adjustment=='proliferation_purity'").HR.item()
    sato=table("Sen2016/sato_scores_endpoints.tsv")
    sa_hr=fit(sato.time_months,sato.event_public,(sato.Th2_full-sato.Th2_full.mean())/sato.Th2_full.std())
    sa_ref=sr.query("endpoint=='SATO_public_all_cause' and scheme=='available' and panel=='Th2_full'").HR.item()
    md=table("SCANB/sample_metadata.tsv").set_index("sample")
    sc=table("SCANB/scores.tsv").query("method=='ssGSEA'").set_index("sample")
    prim=md[~md.index.str.endswith("repl")]
    rep=md[md.index.str.endswith("repl")]
    assert len(prim)==3273 and len(rep)==136 and sc.index.is_unique
    pairs=table("SCANB/paired_libraries.tsv")
    assert (pairs.primary_external.str.split(".").str[:3].apply(tuple)==pairs.repeat_external.str.split(".").str[:3].apply(tuple)).all()
    a=sc.loc[pairs.individual,"Th2_full"].values;b=sc.loc[pairs.repeat_sample,"Th2_full"].values
    ccc=2*np.cov(a,b,ddof=0)[0,1]/(np.var(a)+np.var(b)+(a.mean()-b.mean())**2)
    repref=table("SCANB/repeatability.tsv").query("method=='ssGSEA' and panel=='Th2_full' and stratum=='all'").CCC.item()
    d=prim.join(sc[["Th2_full"]]).dropna(subset=["er status","age at diagnosis","overall survival days","overall survival event"])
    d=d[d["overall survival days"].gt(0)]
    z=pd.DataFrame({"Th2":(d.Th2_full-d.Th2_full.mean())/d.Th2_full.std(),"age":d["age at diagnosis"]/10,"er":d["er status"]})
    sb_hr=fit(d["overall survival days"],d["overall survival event"],z)
    sb_ref=table("SCANB/OS_models.tsv").query("method=='ssGSEA' and group=='ER_known' and model=='Th2_full'").HR.item()
    err=[abs(sen_hr-original),abs(sa_hr-sa_ref),abs(sb_hr-sb_ref)]
    assert max(diff)<1e-12 and max(err)<1e-7 and abs(ccc-repref)<1e-12
    res={"matched_Wu":len(data),"Wu_malignant_evaluable":int(data.malignant_cells.gt(0).sum()),
         "max_Wu_spearman_error":max(diff),"Sen_MAF_files_recounted":len(direct),
         "exact_2016_intersection":len(tc),"SATO_patients":len(sato),
         "SCANB_primaries":len(prim),"verified_repeat_pairs":len(pairs),
         "cross_implementation_HR_errors":{"KIRC_DSS":err[0],"SATO_public_OS":err[1],"SCANB_OS":err[2]},
         "independent_CCC_error":abs(ccc-repref)}
    (OUT/"verification.json").write_text(json.dumps(res,indent=2)+"\n",encoding="utf-8")
    print(res)

if __name__=="__main__":main()

