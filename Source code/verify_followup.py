"""Independent endpoint, source attribution and interaction cross-checks."""
import io
import json
import re
import tarfile

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix
from scipy.stats import CensoredData, chi2, logrank
from statsmodels.duration.hazard_regression import PHReg

from definitions import DERIVED, RAW, ROOT

base=ROOT/"Results"
out=base/"renal_followup"
p=pd.read_csv(out/"published_cohort_scores.tsv",sep="\t")
counts=pd.read_csv(out/"figure6C_counts.tsv",sep="\t")
assert len(p)==839 and (p.prior_match=="left_only").sum()==23
errors=[]
for grp,mask in {"ccRCC":p.pathology.eq("ccRCC"),"ChRCC":p.pathology.eq("ChRCC"),
        "PRCC":p.pathology.str.startswith(("PRCC","KIRP")),"Type2_histology":p.histology_detail.eq("Type 2 Papillary RCC"),
        "Type2_excl_CIMP":p.pathology.eq("PRCC T2")}.items():
    for panel in ("Th2_full","Th2_candidate8","Th2_remaining"):
        mid=p.loc[mask,panel].median()
        for inclusive in (False,True):
            d=p[mask & (p.days.ge(0) if inclusive else p.days.gt(0))].copy()
            high=d[panel]>mid
            arms=[CensoredData.right_censored(q.days.to_numpy(),q.event.eq(0).to_numpy()) for q in (d[high],d[~high])]
            chk=logrank(*arms)
            ref=counts[(counts.group==grp)&(counts.score==panel)&(counts.include_zero==inclusive)].iloc[0]
            assert len(d)==ref.n
            errors.append(abs(chk.pvalue-ref.p))
assert max(errors)<1e-9
draws=pd.read_csv(out/"random_sets.tsv",sep="\t")
assert len(draws)==2000 and draws.draw.is_unique and draws[draws.draw.str.startswith("delete_")].genes.is_unique
cdk=pd.read_csv(base/"cdk46/scores.tsv",sep="\t")
ref=pd.read_csv(base/"cdk46/RB1_interaction.tsv",sep="\t")
interaction_errors=[]
for (panel,method),d in cdk[cdk.study.eq("GSE307843")].groupby(["panel","method"]):
    d=d.assign(parent=(d.genotype=="Parent").astype(int),treated=(d.drug!="DMSO").astype(int))
    design=np.column_stack((np.ones(len(d)),d.parent,d.treated,d.parent*d.treated))
    coeff=np.linalg.lstsq(design,d.score,rcond=None)[0]
    target=ref[(ref.panel==panel)&(ref.method==method)].iloc[0]
    interaction_errors.append(abs(float(coeff[3])-target.parent_minus_KO_delta))
assert max(interaction_errors)<1e-7
panels=json.loads((DERIVED/"renal_panels.json").read_bytes())
genes=panels["Th2_candidate8"]
sc_base=RAW/"GSE159115"
sources=pd.read_csv(base/"renal_cell_sources/panel_sources.tsv",sep="\t")
tested=0
with tarfile.open(sc_base/"GSE159115_RAW.tar") as tar:
    for kind in ("ccRCC","chRCC"):
        anno=pd.read_csv(sc_base/f"GSE159115_{kind}_anno.csv.gz").set_index("cell")
        for sample,d in anno.groupby("sample"):
            member=next(m for m in tar.getmembers() if f"_{sample}_" in m.name)
            with h5py.File(io.BytesIO(tar.extractfile(member).read())) as h:
                g=h["GRCh38"]; names=g["gene_names"].asstr()[:]
                target=np.flatnonzero(np.isin(names,genes))
                assert len(target)==8
                X=csc_matrix((g["data"][:],g["indices"][:],g["indptr"][:]),shape=g["shape"][:])
                counts_sc=pd.Series(np.asarray(X[target,:].sum(axis=0)).ravel(),
                       index=[sample+"_"+b for b in g["barcodes"].asstr()[:]])
            ref=sources[(sources["sample"]==sample)&(sources.panel=="Th2_candidate8")&(sources.group=="Tumor")].iloc[0]
            assert int(counts_sc[d.index].sum())==ref.annotated_panel_UMI
            assert int(counts_sc[d[d.anno.eq("Tumor")].index].sum())==ref.panel_UMI
            tested+=1
assert tested==8
q=pd.read_csv(base/"IMmotion150/patient_flow.tsv",sep="\t").query("eligible")
s=pd.read_csv(base/"renal/IMmotion150_scores.tsv",sep="\t").query("method=='ssGSEA'")
q=q.merge(s,on=["SAMPLE_ID","PATIENT_ID"],validate="one_to_one")
assert q.arm.nunique()==3 and len(q)==263 and q.event.sum()==164
z=(q.Th2_full-q.Th2_full.mean())/q.Th2_full.std()
b=PHReg(q.PFS_MONTHS,z,status=q.event,strata=q.arm,ties="efron").fit().params[0]
r=pd.read_csv(base/"IMmotion150/PFS_models.tsv",sep="\t")
target=r.query("method=='ssGSEA' and model=='Th2_full'").HR.item()
assert abs(np.exp(b)-target)<1e-8
doc={"Ricketts_RNA_patients":len(p),"recovered_previous_missing":23,
 "independent_logrank_comparisons":len(errors),"max_logrank_p_difference":float(max(errors)),
 "targeted_draws_and_matched_sets":len(draws),"single_cell_patients_recounted":tested,
 "RB1_interactions_checked":len(interaction_errors),"max_interaction_difference":float(max(interaction_errors)),
 "IMmotion150_HR_difference":float(abs(np.exp(b)-target)),"IMmotion150_patients":len(q)}
(out/"verification.json").write_text(json.dumps(doc,indent=2)+"\n",encoding="utf-8")
print(doc)

