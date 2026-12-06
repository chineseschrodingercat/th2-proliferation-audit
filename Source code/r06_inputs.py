"""Round-six paths, input locks and native integer UMI aggregation."""
import hashlib
import json
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from r04_common import ROOT
from r04_sc_aggregate import symbols
from r05_cells import GROUPS
from r05_metadata import COHORTS,R5
from run import digest

WORK=ROOT/"Data/derived/round06"
OUT=ROOT/"Results/round06"
PROTOCOL=ROOT/"Protocol"

def verify_lock(path):
    record=json.loads(path.read_text(encoding="utf8"))
    for name,expected in record["sha256"].items():
        if digest(ROOT/name)!=expected:raise ValueError(f"Locked input changed: {name}")
    return record

def freeze(path,files,**meta):
    hashes={p.relative_to(ROOT).as_posix():digest(p) for p in sorted(set(files))}
    if path.exists():
        record=verify_lock(path)
        if record["sha256"]!=hashes or any(record.get(k)!=v for k,v in meta.items()):
            raise ValueError(f"Input inventory differs from {path}")
    else:
        path.write_text(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),**meta,sha256=hashes),indent=2,ensure_ascii=False)+"\n",encoding="utf8")

def aggregate(k):
    folder=WORK/"input"/k
    cells=pd.read_csv(folder/"cells.tsv",sep="\t",dtype=str,keep_default_na=False).set_index("cell",verify_integrity=True)
    feats=pd.read_csv(folder/"genes.tsv",sep="\t",dtype=str,keep_default_na=False)
    X=sparse.load_npz(folder/"matrix.npz").tocsc()
    assert X.shape==(len(feats),len(cells)) and len(cells)>0 and cells.patient.nunique()>=5
    assert set(cells.group)<=set(GROUPS[:8]) and {"MAL","SV"}<=set(cells.group)
    assert not (cells[["patient","label","group"]]=="").any().any()
    assert np.isfinite(X.data).all() and (X.data>=0).all() and (X.data==np.floor(X.data)).all()
    # Aggregate integer counts. Protect sparse multiplication against int32 overflow.
    pts=sorted(cells.patient.unique());n=len(pts)
    code=cells.patient.map(dict(zip(pts,range(n)))).to_numpy()
    grp=cells.group.map({g:i for i,g in enumerate(GROUPS)}).to_numpy()
    rows=[np.arange(len(cells))];cols=[grp*n+code]
    reach=pd.DataFrame(False,index=pts,columns=["S20_reachable","S50_reachable"])
    for p in pts:
        sel=cells.patient.eq(p);mal=cells.index[sel & cells.group.eq("MAL")].sort_values();other=int(sel.sum())-len(mal)
        for f,tag in [(.2,"S20"),(.5,"S50")]:
            if other==0 or len(mal)/(len(mal)+other)<f:continue
            desired=round(other*f/(1-f))
            seed=int.from_bytes(hashlib.sha256(f"9052026,{k},{p},{tag}".encode()).digest()[:8],"little")
            chosen=np.random.default_rng(seed).choice(len(mal),desired,replace=False)
            ix=cells.index.get_indexer(mal[chosen])
            rows.append(ix);cols.append(GROUPS.index(tag)*n+code[ix]);reach.at[p,tag+"_reachable"]=True
    G=sparse.csr_matrix((np.ones(sum(map(len,rows)),np.int64),(np.concatenate(rows),np.concatenate(cols))),shape=(len(cells),len(GROUPS)*n))
    a=(X@G).toarray().astype(np.int64)
    tallies=np.asarray(G.sum(0)).reshape(len(GROUPS),n).T
    native=a.reshape(len(feats),len(GROUPS),n)[:,:8,:].sum(axis=1)
    pc=sparse.csr_matrix((np.ones(len(cells),np.int64),(np.arange(len(cells)),code)),shape=(len(cells),n))
    np.testing.assert_array_equal(native,(X@pc).toarray())
    ens=feats["ensembl"] if "ensembl" in feats else feats.gene
    labels=symbols(feats.gene,ens)
    mapped=pd.DataFrame(a,index=labels);mapped=mapped[mapped.index!=""].groupby(level=0,sort=True).sum()
    cube=mapped.to_numpy().reshape(len(mapped),len(GROUPS),n).transpose(1,0,2);library=a.sum(0).reshape(len(GROUPS),n)
    dest=WORK/"groups";dest.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(tallies,index=pts,columns=GROUPS).join(reach).to_csv(dest/(k+"_cells.tsv"),sep="\t",index_label="patient")
    np.savez_compressed(dest/(k+"_groups.npz"),cube=cube,library=library,genes=np.array(mapped.index,dtype=str),pts=np.array(pts,dtype=str))
    return dict(cancer=k,patients=n,cells=len(cells),native_features=len(feats),mapped_genes=len(mapped),native_UMI=int(library[:8].sum()),mapped_UMI=int(cube[:8].sum()),**{g:int(tallies[:,i].sum()) for i,g in enumerate(GROUPS[:8])})
