"""Extract source-native membership and construct the pre-outcome renal panels."""
import json
import re
import subprocess
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
LIT = ROOT / "Literature"
RAW = ROOT / "Data" / "raw"
DERIVED = ROOT / "Data" / "derived" / "definitions"
CC8 = "NEIL3 CENPF DHFR WDHD1 BIRC5 HELLS CDC25C CDC7".split()
NONIMMUNE = {"SW480 cancer cells", "Normal mucosa", "Blood vessels", "Lymph vessels"}


class GeneMap:
    def __init__(self):
        t = pd.read_csv(RAW / "HGNC/hgnc_complete_set.txt", sep="\t", dtype=str).fillna("")
        t = t[t.status.eq("Approved")]
        self.approved = set(t.symbol)
        self.entrez = dict(zip(t.loc[t.entrez_id.ne(""), "entrez_id"], t.loc[t.entrez_id.ne(""), "symbol"]))
        self.other = defaultdict(set)
        for r in t.itertuples():
            for name in (r.prev_symbol + "|" + r.alias_symbol).split("|"):
                if name:
                    self.other[name].add(r.symbol)

    def resolve(self, name, entrez=""):
        if entrez in self.entrez:
            return self.entrez[entrez], "entrez"
        if name in {"", "NA", "N/A"}:
            return "", "placeholder"
        if name in self.approved:
            return name, "approved"
        candidates = self.other.get(name, set())
        if len(candidates) == 1:
            return next(iter(candidates)), "unique_alias"
        return "", "ambiguous" if candidates else "unmapped"


def workbook(file, sheet, header=0):
    return pd.read_excel(LIT / file, sheet_name=sheet, header=header, dtype=str, keep_default_na=False)


def main():
    DERIVED.mkdir(parents=True, exist_ok=True)
    gm = GeneMap()
    rows = []

    def add(source, cell, gene, locator, probe="", eid="", availability=""):
        approved, reason = gm.resolve(gene, eid)
        rows.append((source, cell, gene, locator, probe, eid, availability, approved, reason))

    pdf = LIT / "Bindea2013/mmc1.pdf"
    pages = subprocess.check_output(["pdftotext", "-enc", "UTF-8", "-f", "28", "-l", "33",
                                     "-layout", str(pdf), "-"]).decode("utf-8").split("\f")
    for page, content in enumerate(pages, 28):
        for line in content.splitlines():
            if not re.search(r"\b\w+_at\b", line):
                continue
            cell, symbol, probe, tail = re.fullmatch(r"(\S.*?)\s+(\S+)\s+(\S+_at)\s*(.*)", line).groups()
            eid = re.search(r"(?<![\w.,])\d+(?=\s|$)", tail)
            add("Bindea_S1", cell, symbol, f"PDF p{page}", probe, eid[0] if eid else "")
    assert len(rows) == 681 and len({r[1] for r in rows} - NONIMMUNE) == 24

    char = workbook("Charoentong2017/mmc3.xlsx", "Sheet1", 2)
    assert len(char) == 782 and char["Cell type"].nunique() == 28
    for i, r in char.iterrows():
        add("Charoentong_S6", r["Cell type"], r["Metagene"], f"Sheet1:{i+4}")
    sen = workbook("Senbabaoglu2016/MOESM2.xlsx", "Table S1", 2)
    for i, r in sen.iterrows():
        add("Senbabaoglu_S1", r["Cell type"], r.Symbol, f"Table S1:{i+4}", availability=r["in RNA-SEQ"])
    rcc = workbook("Ricketts2018/mmc5.xlsx", 0)
    idx = rcc.index[rcc.iloc[:, 0].eq("Th2_Cells")].item()
    for j, gene in enumerate(rcc.iloc[idx, 4:], 5):
        if gene:
            add("Ricketts_S4", "Th2_Cells", gene, f"Table S4:R{idx+2}C{j}")
    gdc = "Thorsson2018/PanImmune_GeneSet_Definitions.xlsx"
    genes = workbook(gdc, "Genes")
    for i, r in genes.iterrows():
        add("PanImmune", r.SetName, r.Gene, f"Genes:{i+2}")
    sets = workbook(gdc, "setSources")
    sets["n_listed_rows"] = sets.SetName.map(genes.SetName.value_counts()).fillna(0).astype(int)
    sets.to_csv(DERIVED / "panimmune_inventory.tsv", sep="\t", index=False)
    df = pd.DataFrame(rows, columns=["source", "set", "original", "location", "probe", "entrez",
                                     "in_source_rnaseq", "approved", "mapping"])
    df.to_csv(DERIVED / "source_membership.tsv", sep="\t", index=False)
    sizes = df.groupby(["source", "set"], sort=False).agg(
        rows=("original","size"), source_labels=("original","nunique"),
        mapped_genes=("approved",lambda x: x[x.ne("")].nunique()),
        unresolved_rows=("approved",lambda x: x.eq("").sum()))
    sizes.to_csv(DERIVED / "set_counts.tsv", sep="\t")
    targets = {"Bindea_S1":"Th2 cells", "Senbabaoglu_S1":"Th2 cells", "Ricketts_S4":"Th2_Cells",
               "PanImmune":"Th2 cells", "Charoentong_S6":"Type 2 T helper cell"}
    selected = df[df.apply(lambda r: targets[r.source] == r["set"], axis=1)].copy()
    selected.to_csv(DERIVED / "th2_provenance.tsv", sep="\t", index=False)
    full = set(selected.loc[(selected.source == "Ricketts_S4") & selected.approved.ne(""), "approved"])
    assert len(full) == 26 and set(CC8) <= full
    for source in ("Bindea_S1", "PanImmune", "Senbabaoglu_S1"):
        assert set(selected.loc[(selected.source == source) & selected.approved.ne(""), "approved"]) == full
    panels = {"Th2_full":sorted(full), "Th2_candidate8":sorted(CC8), "Th2_remaining":sorted(full-set(CC8))}
    # Exclude every resolvable source label, even ambiguous aliases and nonimmune reference rows.
    forbidden = set(df.approved) | set(df.original)
    for name in set(df.loc[df.mapping.eq("ambiguous"),"original"]):
        forbidden.update(gm.other[name])
    first = set()
    records = []
    for label in ("E2F_TARGETS", "G2M_CHECKPOINT"):
        key = "HALLMARK_" + label
        original = json.loads((RAW / "MSigDB" / (key + ".json")).read_bytes())[key]["geneSymbols"]
        kept = set()
        for gene in original:
            approved, reason = gm.resolve(gene)
            status = ("unmapped" if not approved else "tested_signature" if approved in forbidden else
                      "in_primary_E2F" if approved in first else "retained")
            if status == "retained":
                kept.add(approved)
            records.append((label, gene, approved, reason, status))
        assert len(kept) >= 10 and not (kept & forbidden)
        panels[label] = sorted(kept)
        first |= kept
    pd.DataFrame(records, columns=["panel","original","approved","mapping","decision"]).to_csv(
        DERIVED / "control_membership.tsv", sep="\t", index=False)
    (DERIVED / "renal_panels.json").write_text(json.dumps(panels, indent=2) + "\n", encoding="utf-8")
    print("Source rows", len(df), "renal panel sizes", {k:len(v) for k,v in panels.items()})


if __name__ == "__main__":
    main()
