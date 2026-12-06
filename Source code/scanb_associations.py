"""Compare independent proliferation references, scoring methods, and the pilot definition."""
import numpy as np
import pandas as pd
from renal_scores import corr_matrix
from three_cohort_common import OUT,SEED,bootcorr

out=OUT/"SCANB"
scores=pd.read_csv(out/"scores.tsv",sep="\t")
md=pd.read_csv(out/"sample_metadata.tsv",sep="\t").set_index("sample")
md=md[~md.index.str.endswith("repl")]
panels=["Th2_full","Th2_candidate8","Th2_remaining","E2F_TARGETS","G2M_CHECKPOINT"]
rows=[]
for method,d in scores.groupby("method"):
    for label,sub in [("all",md),("ER_positive",md[md["er status"]==1]),("ER_negative",md[md["er status"]==0])]:
        s=d.set_index("sample").loc[sub.index,panels]
        vals=s.values
        obs=s.corr(method="spearman").values
        rng=np.random.default_rng(SEED)
        bs=[]
        for _ in range(40):
            ix=rng.integers(0,len(vals),(25,len(vals)))
            bs.append(corr_matrix(vals[ix]))
        lo,hi=np.quantile(np.concatenate(bs),[.025,.975],axis=0)
        for i in range(3):
            for j in [3,4]:
                rows.append((method,label,panels[i],panels[j],len(vals),obs[i,j],lo[i,j],hi[i,j]))
for panel in panels[:3]:
    rows.append(("legacy_z_mean","all",panel,"old_prolif",*bootcorr(md["legacy_"+panel],md.legacy_old_prolif)))
    pivot=scores.pivot(index="sample",columns="method",values=panel).loc[md.index]
    rows.append(("cross_method","all",panel,"ssGSEA_vs_centered",*bootcorr(pivot.ssGSEA,pivot.centered_mean)))
pd.DataFrame(rows,columns="method group panel other n rho lower95 upper95".split()).to_csv(out/"expression_correlations.tsv",sep="\t",index=False)

