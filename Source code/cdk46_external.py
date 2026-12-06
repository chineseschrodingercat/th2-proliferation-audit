"""Outcome-aware follow-up registration, independently sourced T-47D experiment."""
import gzip
import json
import re

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from cdk46_perturbation import OUT, compare
from definitions import DERIVED, RAW
from renal_scores import score


def main():
    base=RAW/"CDK46/GSE297939"
    family=gzip.open(base/"GSE297939_family.soft.gz","rt",encoding="utf-8").read()
    rows=[]
    for block in family.split("^SAMPLE = ")[1:]:
        gsm=block.splitlines()[0].strip()
        strategy=re.search(r"^!Sample_library_strategy = (.*)$",block,re.M)[1].strip()
        title=re.search(r"^!Sample_title = (.*)$",block,re.M)[1].strip()
        name=re.search(r"^!Sample_description = Library name: (.*)$",block,re.M)
        rows.append((gsm,strategy,title,name[1].strip() if name else "",
                     "DMSO" if "dmso" in title.lower() else "Palbociclib"))
    md=pd.DataFrame(rows,columns=["GSM","strategy","title","matrix_key","treatment"])
    md.to_csv(OUT/"external_sample_flow.tsv",sep="\t",index=False)
    sel=md[md.strategy=="RNA-Seq"].set_index("matrix_key",verify_integrity=True)
    assert len(sel)==6 and sel.treatment.value_counts().to_dict()=={"DMSO":3,"Palbociclib":3}
    raw=pd.read_csv(next(base.glob("*FPKM*")),sep="\t",index_col=0)
    assert set(raw.columns)-set(sel.index)=={"avg.fpkm.dmso","avg.fpkm.palbo"}
    raw=raw[sel.index]
    h=pd.read_csv(RAW/"HGNC/hgnc_complete_set.txt",sep="\t",dtype=str).fillna("")
    h=h[h.ensembl_gene_id.ne("")&h.status.eq("Approved")]
    h=h[~h.ensembl_gene_id.duplicated(keep=False)].set_index("ensembl_gene_id")
    raw.index=raw.index.str.split(".").str[0].map(h.symbol)
    mat=raw[raw.index.notna()].groupby(level=0).sum()
    assert np.isfinite(mat.values).all() and mat.min().min()>=0
    ranks=rankdata(mat,axis=0)
    effects=[]
    panels=json.loads((DERIVED/"renal_panels.json").read_bytes())
    samples=sel.copy()
    for panel,genes in panels.items():
        gs=mat.index.intersection(genes)
        values=score(ranks,mat.index.get_indexer(gs))
        samples[panel]=values
        treated=sel.treatment.eq("Palbociclib").to_numpy()
        effects.append(dict(panel=panel,defined=len(genes),present=len(gs),
             detected=int(mat.loc[gs].gt(0).any(axis=1).sum()),missing=",".join(sorted(set(genes)-set(gs))),
             eligible=len(gs)>=.8*len(genes),mapped_background=len(mat),**compare(values[treated],values[~treated])))
    samples.to_csv(OUT/"external_FPKM_scores.tsv",sep="\t")
    result=pd.DataFrame(effects)
    result.to_csv(OUT/"external_T47D.tsv",sep="\t",index=False)
    print(result[["panel","present","delta","d","d_low95","d_high95","eligible"]].round(2).to_string(index=False))


if __name__=="__main__":
    main()

