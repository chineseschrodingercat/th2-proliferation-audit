"""Reconstruct the Ricketts RNA cohort, centralised mean scores and random controls."""
import hashlib
import io
import json
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

from definitions import DERIVED, LIT, RAW, ROOT, GeneMap

OUT = ROOT / "Results/renal_followup"
PREP = ROOT / "Data/derived/ricketts_followup"
SEED = 902026


def run():
    OUT.mkdir(exist_ok=True, parents=True)
    PREP.mkdir(exist_ok=True, parents=True)
    source = pd.read_excel(LIT / "Ricketts2018/mmc2.xlsx").loc[lambda x:x["PanKidney mRNA data (1=included)"].eq(1)]
    source = source.set_index("bcr_patient_barcode",verify_integrity=True)
    pack = next((RAW/"Firehose_KIPAN_20160128").glob("*.tar.gz"))
    assert hashlib.md5(pack.read_bytes()).hexdigest() in Path(str(pack)+".md5").read_text()
    with tarfile.open(pack,"r|gz") as tar:
        for member in tar:
            if member.name.endswith(".data.txt"):
                mat = pd.read_csv(io.BytesIO(tar.extractfile(member).read()),sep="\t",skiprows=[1],index_col=0)
                break
    primary = mat.loc[:,[x for x in mat.columns if x[13:15]=="01"]].copy()
    ids = pd.Series(primary.columns,index=[x[:12] for x in primary.columns])
    assert ids.index.is_unique and len(source)==839 and source.index.isin(ids.index).all()
    primary = primary[ids[source.index]]
    primary.columns = source.index
    eid = primary.index.str.rsplit("|",n=1).str[-1]
    gm = GeneMap()
    # Match the historical numeric identifiers. Do not assign an unresolved numeric record by name.
    mapped = pd.Series(eid).map(gm.entrez)
    named = primary.set_axis(mapped).dropna(axis=0,how="all")
    named = named.loc[named.index.notna()].groupby(level=0,sort=True).mean()
    assert np.isfinite(named.to_numpy()).all() and named.min().min()>=0
    log = np.log2(named+1)
    centered = log.sub(log.mean(axis=1),axis=0)
    panels = json.loads((DERIVED/"renal_panels.json").read_bytes())
    patients = pd.DataFrame(index=source.index)
    patients.index.name = "patient"
    patients["rna_barcode"] = ids.loc[source.index].values
    patients["pathology"] = source["PanKidney Pathology"]
    patients["histology_detail"] = source["Additional Pathology Data"]
    patients["days"] = pd.to_numeric(source.Survival,errors="coerce")
    patients["event"] = source.vital_status.map({"Alive":0,"Dead":1})
    assert patients.event.notna().all()
    for key, genes in panels.items():
        assert set(genes) <= set(centered.index)
        patients[key] = centered.loc[genes].mean(axis=0)
    patients["Th2_uncentered"] = log.loc[panels["Th2_full"]].mean(axis=0)
    old = pd.read_csv(ROOT/"Results/renal/Ricketts_S1_patient_match.tsv",sep="\t").set_index("PATIENT_ID")
    patients["prior_match"] = old.loc[patients.index,"_merge"]
    patients.to_csv(OUT/"published_cohort_scores.tsv",sep="\t")
    patients.groupby("pathology").agg(n=("event","size"),positive_time=("days",lambda s:s.gt(0).sum()),
        raw_Th2_median=("Th2_uncentered","median"),raw_Th2_q1=("Th2_uncentered",lambda s:s.quantile(.25)),
        raw_Th2_q3=("Th2_uncentered",lambda s:s.quantile(.75))).to_csv(OUT/"figure6B_distribution.tsv",sep="\t")
    rng = np.random.default_rng(SEED)
    full = panels["Th2_full"]
    seen = {tuple(sorted(panels["Th2_remaining"]))}
    draws = {}
    while len(draws)<1000:
        genes = tuple(sorted(rng.choice(full,size=18,replace=False)))
        if genes not in seen:
            draws[f"delete_{len(draws)+1:04d}"] = list(genes)
            seen.add(genes)
    means = log.mean(axis=1)
    bins = pd.qcut(means.rank(method="first"),10,labels=False)
    permitted = ~means.index.isin(set(full+panels["E2F_TARGETS"]+panels["G2M_CHECKPOINT"])) & log.std(axis=1).gt(0)
    counts = bins.loc[full].value_counts().sort_index()
    pools = {j:means.index[permitted & bins.eq(j)].to_numpy() for j in counts.index}
    for i in range(1000):
        genes = [str(g) for j,n in counts.items() for g in rng.choice(pools[j],int(n),replace=False)]
        draws[f"background_{i+1:04d}"] = genes
    pd.DataFrame([(k,",".join(g)) for k,g in draws.items()],columns=["draw","genes"]).to_csv(
        OUT/"random_sets.tsv",sep="\t",index=False)
    controls = pd.DataFrame({k:centered.loc[g].mean(axis=0) for k,g in draws.items()})
    controls.to_csv(PREP/"random_scores.tsv.gz",sep="\t",index_label="patient",
                    compression={"method":"gzip","mtime":0})
    print("RNA patients",len(patients),"recovered",patients.prior_match.eq("left_only").sum(),"random sets",len(draws))


if __name__=="__main__":
    run()

