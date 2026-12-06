"""Patient-level expression audit. This entry never reads patient outcome tables."""
import itertools
import json

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from definitions import DERIVED, RAW, ROOT, GeneMap

OUT = ROOT / "Results" / "renal"
COHORTS = ("KIRC", "KIRP", "KICH", "IMmotion150")
METHODS = ("ssGSEA", "z_mean", "centered_mean")


def score(ranks, indices):
    # Integral of the hit-minus-miss running sum. A gene at ascending rank r
    # contributes to r cumulative steps; midranks average tied permutations.
    n, k = len(ranks), len(indices)
    hit = ranks[indices]
    weights = hit ** 0.25
    return ((hit * weights).sum(axis=0) / weights.sum(axis=0)
            - (n*(n+1)/2 - hit.sum(axis=0)) / (n-k))


def check_scoring():
    x = np.array([0, 0, 2, 3, 3])
    ranks = rankdata(x)
    ix = [1, 2, 4]
    hit = np.isin(np.arange(len(x)), ix)
    integrals = []
    for order in itertools.permutations(range(len(x))):
        order = list(order)
        if np.any(np.diff(x[order]) > 0):
            continue
        steps = np.where(hit, ranks**0.25 / (ranks[ix]**0.25).sum(), -1 / (len(x)-len(ix)))
        integrals.append(steps[order].cumsum().sum())
    np.testing.assert_allclose(score(ranks[:, None], ix)[0], np.mean(integrals), atol=1e-12)


def corr_matrix(values):
    ranks = rankdata(values, axis=1)
    ranks -= ranks.mean(axis=1, keepdims=True)
    z = ranks / np.sqrt((ranks*ranks).sum(axis=1, keepdims=True))
    return z.transpose(0, 2, 1) @ z


def correlations(cohort, method, table):
    values = table.to_numpy()
    observed = corr_matrix(values[None])[0]
    np.testing.assert_allclose(observed, table.corr(method="spearman"), atol=1e-12)
    rng = np.random.default_rng(902026)
    samples = []
    for _ in range(20):
        indices = rng.integers(0, len(values), size=(50, len(values)))
        samples.append(corr_matrix(values[indices]))
    lo, hi = np.quantile(np.concatenate(samples), [0.025, 0.975], axis=0)
    return [(cohort, method, len(values), table.columns[i], table.columns[j],
             observed[i,j], lo[i,j], hi[i,j]) for i,j in itertools.combinations(range(len(table.columns)),2)]


def cohort_scores(cohort, gm, panels):
    base = RAW / cohort
    trial = cohort == "IMmotion150"
    file = "data_mrna_seq_tpm.txt" if trial else "data_mrna_seq_v2_rsem.txt"
    data = pd.read_csv(base / file, sep="\t", keep_default_na=False,
                       dtype={"Hugo_Symbol":str, "Entrez_Gene_Id":str})
    symbols = data.pop("Hugo_Symbol")
    ids = [""] * len(data) if trial else data.pop("Entrez_Gene_Id")
    mapping = [gm.resolve(g,e) for g,e in zip(symbols,ids)]
    audit = pd.DataFrame({"source_symbol":symbols, "entrez":ids,
                          "approved":[m[0] for m in mapping], "mapping":[m[1] for m in mapping]})
    audit.to_csv(OUT / f"{cohort}_gene_mapping.tsv.gz", sep="\t",index=False,compression={"method":"gzip","mtime":0})
    data.index = audit.approved
    md = pd.read_csv(base / "data_clinical_sample.txt", sep="\t", comment="#", dtype=str,
                     usecols=["PATIENT_ID","SAMPLE_ID","SAMPLE_TYPE"]).set_index("SAMPLE_ID",verify_integrity=True)
    included = md.reindex(data.columns).sort_index()
    assert included.PATIENT_ID.notna().all()
    included["decision"] = "included"
    if not trial:
        primary = included.SAMPLE_TYPE.eq("Primary") & included.index.str.endswith("-01")
        included.loc[~primary,"decision"] = "not_primary_01"
    eligible = included.loc[included.decision.eq("included")]
    included.loc[eligible[eligible.PATIENT_ID.duplicated()].index, "decision"] = "another_sample_selected"
    included.index.name = "SAMPLE_ID"
    included.to_csv(OUT / f"{cohort}_sample_flow.tsv",sep="\t")
    kept = included[included.decision.eq("included")]
    data = data.loc[data.index != "", kept.index].groupby(level=0, sort=True).mean()
    arr = data.to_numpy()
    assert np.isfinite(arr).all() and arr.min() >= 0
    ranks = rankdata(arr, axis=0)
    logx = np.log2(arr + 1)
    centered = logx - logx.mean(axis=1, keepdims=True)
    sd = logx.std(axis=1, ddof=1)
    results = {k:{} for k in METHODS}
    coverage = []
    for name, genes in panels.items():
        present = data.index.intersection(genes)
        pos = data.index.get_indexer(present)
        active = pos[sd[pos] > 0]
        assert len(active) >= 0.8 * len(genes), (cohort, name, len(active))
        coverage.append((cohort,name,len(genes),len(pos),len(active),",".join(sorted(set(genes)-set(present))),
                         ",".join(data.index[pos[sd[pos]==0]])))
        results["ssGSEA"][name] = score(ranks, pos)
        results["centered_mean"][name] = centered[pos].mean(axis=0)
        results["z_mean"][name] = (centered[active] / sd[active,None]).mean(axis=0)
    correlations_out = []
    stacked = []
    for method, cols in results.items():
        scores = pd.DataFrame(cols,index=kept.index)
        correlations_out.extend(correlations(cohort,method,scores))
        scores.insert(0,"method",method)
        scores.insert(0,"PATIENT_ID",kept.PATIENT_ID)
        stacked.append(scores)
    pd.concat(stacked).to_csv(OUT / f"{cohort}_scores.tsv",sep="\t")
    flow = (cohort,len(md),len(included),len(kept),len(symbols),sum(audit.approved.ne("")),len(data))
    return flow, coverage, correlations_out


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    check_scoring()
    panels = json.loads((DERIVED / "renal_panels.json").read_bytes())
    gm = GeneMap()
    flow, coverage, corrs = [], [], []
    for cohort in COHORTS:
        counts, cov, cor = cohort_scores(cohort,gm,panels)
        flow.append(counts)
        coverage.extend(cov)
        corrs.extend(cor)
    for fn, rows, columns in [
        ("expression_flow",flow,"cohort metadata_samples expression_samples patients raw_gene_rows mapped_rows distinct_genes"),
        ("panel_coverage",coverage,"cohort panel defined measured variable missing constant"),
        ("score_correlations",corrs,"cohort method patients panel_a panel_b rho lower95 upper95")]:
        pd.DataFrame(rows,columns=columns.split()).to_csv(OUT / (fn+".tsv"),sep="\t",index=False)
    print(pd.DataFrame(flow).to_string(index=False, header=False))


if __name__ == "__main__":
    main()
