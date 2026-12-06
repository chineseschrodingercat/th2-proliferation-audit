"""Independent numerical checks of enrichment scores and KIRC Cox results."""
import json
from pathlib import Path

import gseapy
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from statsmodels.duration.hazard_regression import PHReg

from definitions import DERIVED, RAW, ROOT
from renal_scores import score, check_scoring

out = ROOT / "Results/renal"
check_scoring()
rng = np.random.default_rng(532)
x = rng.lognormal(size=(300,15))
genes = [f"G{i:04}" for i in range(len(x))]
df = pd.DataFrame(x,index=genes,columns=[f"s{i}" for i in range(15)])
idx = list(range(3,120,4))
ref = gseapy.ssgsea(data=df,gene_sets={"example":[genes[i] for i in idx]},outdir=None,
                    min_size=5,max_size=300,weight=.25,sample_norm_method="rank",correl_norm_type="rank",
                    permutation_num=0,threads=1,verbose=False).res2d
deviation = float(np.max(abs(ref.set_index("Name").loc[df.columns,"ES"].astype(float).values
                             - score(rankdata(x,axis=0),idx))))
assert deviation < 1e-9
panels = json.loads((DERIVED / "renal_panels.json").read_bytes())
assert set(panels["Th2_candidate8"]).isdisjoint(panels["Th2_remaining"])
assert set(panels["Th2_remaining"]) | set(panels["Th2_candidate8"]) == set(panels["Th2_full"])
assert set(panels["E2F_TARGETS"]).isdisjoint(panels["G2M_CHECKPOINT"])
coverage = pd.read_csv(out / "panel_coverage.tsv",sep="\t")
assert (coverage.defined == coverage.variable).all() and len(coverage)==20

p = pd.read_csv(RAW/"KIRC/data_clinical_patient.txt",sep="\t",comment="#").set_index("PATIENT_ID")
s = pd.read_csv(out/"KIRC_scores.tsv",sep="\t").query("method=='ssGSEA'").set_index("PATIENT_ID")
d = s.join(p[["AGE","AJCC_PATHOLOGIC_TUMOR_STAGE","OS_MONTHS","OS_STATUS"]]).dropna()
d = d[d.OS_MONTHS.gt(0) & d.OS_STATUS.isin(["0:LIVING","1:DECEASED"]) & d.AGE.gt(0)]
terms = list(panels)
z = (d[terms]-d[terms].mean()) / d[terms].std()
adjust = pd.concat([d.AGE.div(10).rename("age10"),
                    pd.get_dummies(d.AJCC_PATHOLOGIC_TUMOR_STAGE,drop_first=True,dtype=float)],axis=1)
fits = pd.read_csv(out/"OS_fits.tsv",sep="\t").query("cohort=='KIRC' and method=='ssGSEA' and adjusted")
errors = []
for name, ref_rows in fits.groupby("model"):
    variables = name.split("+")
    design = pd.concat([z[variables],adjust],axis=1)
    model = PHReg(d.OS_MONTHS,design,status=d.OS_STATUS.eq("1:DECEASED").astype(int),ties="efron").fit()
    expected = ref_rows.set_index("term").loc[variables,"beta"].to_numpy()
    errors.extend(abs(model.params[:len(variables)]-expected))
assert max(errors) < 1e-7
summary = {"tie_permutation_check":"pass", "GSEApy_version":gseapy.__version__,
           "GSEApy_no_ties_max_absolute_ES_difference":deviation,
           "KIRC_checked_models":int(fits.model.nunique()),"KIRC_checked_patients":len(d),
           "KIRC_Cox_cross_implementation_max_absolute_beta_difference":float(max(errors)),
           "all_20_cohort_panel_combinations_have_full_coverage":True}
(out/"verification.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
print(summary)
