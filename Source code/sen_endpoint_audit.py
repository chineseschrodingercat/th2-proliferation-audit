"""Show where the public TCGA DSS labels originate and test a same-vintage proxy."""
import numpy as np
import pandas as pd
from statsmodels.duration.hazard_regression import PHReg
from three_cohort_common import OUT
from definitions import RAW

base=RAW/"Sen2016";out=OUT/"Sen2016"
s=pd.read_csv(out/"tcga_scores_endpoints.tsv",sep="\t").set_index("patient")
c=pd.read_excel(base/"kirc2013_clinical.xlsx").set_index("TCGA Sample Code").loc[s.index]
cdr=pd.read_excel(base/"TCGA_CDR.xlsx",sheet_name="TCGA-CDR").query("type=='KIRC'").set_index("bcr_patient_barcode").loc[s.index]
s["original_tumor_status"]=c["Composite Tumor Status"]
s["cdr_cause_of_death"]=cdr.cause_of_death
s["event_2012_proxy"]=np.where(s.event_composite==0,0,s.original_tumor_status.map({"WITH TUMOR":1,"TUMOR FREE":0}))
s[["days_composite","event_composite","original_tumor_status","event_2012_proxy","days_DSS","event_DSS","cdr_cause_of_death"]].to_csv(out/"endpoint_provenance.tsv",sep="\t")
rows=[]
for name,adj in [("available",[]),("unadjusted_common",[]),("plus_E2F_purity",["E2F_TARGETS","purity"])]:
    common=["E2F_TARGETS","purity"] if name!="available" else []
    d=s.dropna(subset=["Th2_full","event_2012_proxy","days_composite"]+common)
    d=d[d.days_composite>0]
    x=d[["Th2_full"]+adj].copy()
    for col in x.columns.difference(["purity"]):x[col]=(x[col]-x[col].mean())/x[col].std()
    m=PHReg(d.days_composite,x,status=d.event_2012_proxy,ties="efron").fit()
    rows.append((name,len(d),int(d.event_2012_proxy.sum()),np.exp(m.params[0]),*np.exp(m.conf_int()[0])))
pd.DataFrame(rows,columns="model n proxy_events HR lower upper".split()).to_csv(out/"2012_death_with_tumor_sensitivity.tsv",sep="\t",index=False)

