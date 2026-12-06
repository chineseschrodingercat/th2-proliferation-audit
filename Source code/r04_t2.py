import hashlib,io,tarfile
import pandas as pd
import numpy as np
from r04_common import *
out=OUT/"T2";out.mkdir(exist_ok=True)
s=pd.read_csv(ROOT/"Results/renal_followup/published_cohort_scores.tsv",sep="\t").set_index("patient")
pack=next((RAW/"Firehose_KIPAN_20160128").glob("*.tar.gz"))
assert hashlib.md5(pack.read_bytes()).hexdigest() in (pack.parent/(pack.name+".md5")).read_text()
with tarfile.open(pack) as t:
    m=next(x for x in t if x.name.endswith(".data.txt"))
    frame=pd.read_csv(io.BytesIO(t.extractfile(m).read()),sep="\t",index_col=0,skiprows=[1])
frame=frame[s.rna_barcode];frame.columns=s.index;gm=GeneMap()
ids=pd.Index([gm.entrez.get(k.rsplit("|",1)[-1],"") for k in frame.index]);frame.index=ids
log=np.log2(1+frame[frame.index!=""].groupby(level=0).mean())
draws=random_sets(log,CORE,set(sum(P.values(),[])),SEED)
draws={k:v for k,v in draws.items() if k.startswith("match18")}
assert all(len(set(v))==18 for v in draws.values())
m,_=design(log.index,draws);a=(m@log.values)/18
a-=a.mean(axis=1,keepdims=True);a.astype("<f8").tofile(WORK/"T2_random18.bin")
orig=log.loc[CORE["Th2_remaining"]].mean();np.testing.assert_allclose(orig-orig.mean(),s.Th2_remaining,atol=1e-10)
pd.DataFrame([(k,",".join(v)) for k,v in draws.items()],columns=["draw","genes"]).to_csv(out/"draws.tsv",sep="\t",index=False)

