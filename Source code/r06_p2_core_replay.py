"""Replay the core blind lock in a disposable directory without endpoint access."""
import datetime as dt
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

import r06_p2_core_blind as core


def verify_dice_independently():
    """Cross-check the frozen top-100 with per-column gene-level summation."""
    mapping=pd.read_csv(core.OUT/"dice_feature_map.tsv",sep="\t").query("retained").set_index("id").approved
    ref=pd.read_csv(core.OLD/"DICE_mean_tpm_merged.csv").set_index("gene")
    cols=[k for k in ref if k.startswith(("NK cell","Monocyte","B cell"))]
    nont=ref.loc[mapping.index,cols].assign(hgnc=mapping).groupby("hgnc")[cols].sum()
    ref_log=np.log2(1+nont).mean(axis=1)
    locked=json.loads((core.OUT/"core_sets.json").read_text(encoding="utf-8"))
    matches={}
    for k in ["CD4_NAIVE","CD4_STIM","CD8_NAIVE","CD8_STIM"]:
        raw=pd.read_csv(core.OLD/f"DICE_{k}.csv")
        samples=raw.columns[3:].tolist()
        raw.index=raw.Feature_name.str.replace(r"\.\d+(?=_|$)","",regex=True)
        gsum=raw.loc[mapping.index,samples].assign(hgnc=mapping).groupby("hgnc")[samples].sum()
        metric=(np.log2(1+gsum.mean(axis=1))-ref_log)
        rank=sorted(metric[metric>0].items(),key=lambda kv:(-kv[1],kv[0]))
        ours=[gene for gene,_ in rank[:100]]
        assert ours==locked["DICE/"+k],k
        matches[k]=len(ours)
    return matches


if __name__=="__main__":
    root=core.OUT
    lock=root/"core_blind_lock.json"
    record=json.loads(lock.read_bytes())
    for name,value in record["inputs"].items():
        assert core.digest(core.ROOT/name)==value,name
    for name,value in record["outputs"].items():
        assert core.digest(root/name)==value,name
    with TemporaryDirectory(prefix="S09_P2_blind_") as temp:
        core.OUT=Path(temp)
        core.main()
        assert json.loads((core.OUT/lock.name).read_bytes())==record
        core.OUT=root
    ids=verify_dice_independently()
    report=dict(blind_lock_sha256=core.digest(lock),
        blind_lock_written_utc=dt.datetime.fromtimestamp(lock.stat().st_mtime,dt.timezone.utc).isoformat(),
        isolated_replay_equal=True,n_outputs_checked=len(record["outputs"]),
        independently_recomputed_DICE_ordered_top100=ids)
    (root/"core_replay_receipt.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(report)
