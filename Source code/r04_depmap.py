import re,hashlib
import numpy as np
import pandas as pd
from r04_common import *
from three_cohort_common import bootcorr

def main():
    b=BASE/"DepMap24Q4";out=OUT/"T4"
    with (b/"expression.csv").open("rb") as f:assert hashlib.file_digest(f,"md5").hexdigest()=="71794802b750ce77c422dad0720a40af"
    x=pd.read_csv(b/"expression.csv",index_col=0)
    m=pd.read_csv(b/"model.csv",dtype=str).set_index("ModelID",verify_integrity=True)
    deflt=pd.read_csv(b/"default.csv").query("ProfileType=='rna'").set_index("ModelID",verify_integrity=True)
    profile=pd.read_csv(b/"profiles.csv",dtype=str).set_index("ProfileID",verify_integrity=True)
    cond=pd.read_csv(b/"condition.csv",dtype=str).set_index("ModelConditionID",verify_integrity=True)
    d=m.reindex(x.index).join(deflt[["ProfileID"]])
    d["condition_ID"]=d.ProfileID.map(profile.ModelCondition)
    for col in ["CellFormat","PrescreenTreatmentDrug","AnchorDrug"]: d[col]=d.condition_ID.map(cond[col])
    d["decision"]="include"
    reasons=[("no_model_annotation",d.ModelType.isna()),("not_cell_line",d.ModelType.ne("Cell Line")),
             ("missing_default_condition",d.condition_ID.isna()|~d.condition_ID.isin(cond.index)),
             ("blood_or_undefined_lineage",d.OncotreeLineage.isna()|d.OncotreeLineage.isin(["Myeloid","Lymphoid","B lymphoblast","Normal","Fibroblast"])),
             ("noncancer_or_unknown_disease",d.OncotreePrimaryDisease.isna()|d.OncotreePrimaryDisease.str.contains("Non-Cancerous|Non-Neoplastic",case=False,na=False)),
             ("engineered",d.EngineeredModel.notna()),("drug_condition",d.PrescreenTreatmentDrug.notna()|d.AnchorDrug.notna()),
             ("explicit_coculture",d.PublicComments.fillna("").str.contains(r"co[- ]?cultur",case=False))]
    for reason,mask in reasons:d.loc[d.decision.eq("include")&mask,"decision"]=reason
    d.index.name="ModelID"
    d[["ProfileID","condition_ID","CellLineName","OncotreeLineage","OncotreePrimaryDisease","ModelType","CellFormat","decision"]].to_csv(out/"DepMap_selection.tsv",sep="\t")
    kept=d[d.decision=="include"]
    x=x.loc[kept.index].T
    gm=GeneMap();x.index=[gm.resolve(*re.fullmatch(r"(.*) \((\d+)\)",name).groups())[0] if re.fullmatch(r"(.*) \((\d+)\)",name) else "" for name in x.index]
    x=x[x.index!=""].dropna().groupby(level=0).mean()
    es,avg,cov=score_sets(x,CORE); rows=[]; allscores=[]
    for method,a in [("ssGSEA",es),("centered",avg)]:
        scores=pd.DataFrame(a.T,index=x.columns,columns=CORE);scores["lineage"]=kept.OncotreeLineage
        allscores.append(scores.assign(method=method))
        for line,sub in list(scores.groupby("lineage"))+[("all_unadjusted",scores)]:
            for name in CORE:
                v=sub[name]; n=len(v)
                _,r,lo,hi=bootcorr(v,sub.E2F_TARGETS) if n>=5 and v.nunique()>1 else (n,np.nan,np.nan,np.nan)
                rows.append((line,method,name,n,v.mean(),v.std(),v.quantile(.25),v.median(),v.quantile(.75),r,lo,hi))
    pd.concat(allscores).to_csv(out/"DepMap_scores.tsv",sep="\t",index_label="ModelID")
    pd.DataFrame(rows,columns="lineage method panel n mean SD Q1 median Q3 rho_E2F lo hi".split()).to_csv(out/"DepMap_lineage.tsv",sep="\t",index=False)
    pd.DataFrame({"panel":list(CORE),"defined":[len(v) for v in CORE.values()],"measured":cov}).to_csv(out/"DepMap_coverage.tsv",sep="\t",index=False)
if __name__=="__main__":main()

