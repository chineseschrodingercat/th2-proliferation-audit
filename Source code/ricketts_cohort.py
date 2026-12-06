"""Match published pathology and RNA inclusion to audited TCGA patient IDs."""
import pandas as pd

from definitions import LIT, ROOT

out = ROOT / "Results" / "renal"
fields = ["bcr_patient_barcode", "PanKidney Pathology", "Additional Pathology Data",
          "Original TCGA project", "PanKidney mRNA data (1=included)"]
src = pd.read_excel(LIT / "Ricketts2018/mmc2.xlsx", usecols=fields)
source = src[src[fields[4]].eq(1)].rename(columns={fields[0]:"PATIENT_ID"})
assert len(source) == 839 and source.PATIENT_ID.is_unique
local = []
for k in ("KIRC","KIRP","KICH"):
    d = pd.read_csv(out / f"{k}_sample_flow.tsv", sep="\t").query("decision == 'included'")
    local.append(d[["PATIENT_ID","SAMPLE_ID"]].assign(current_project=k))
matched = source.merge(pd.concat(local), on="PATIENT_ID", how="outer", indicator=True, validate="one_to_one")
matched.to_csv(out / "Ricketts_S1_patient_match.tsv", sep="\t", index=False)
summary = pd.crosstab(matched["PanKidney Pathology"].fillna("outside_Ricketts_RNA_set"), matched["_merge"])
summary.to_csv(out / "Ricketts_S1_match_counts.tsv",sep="\t")
print(summary)
