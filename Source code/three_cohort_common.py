"""Shared scoring and paired uncertainty for the three-cohort extension."""
import json
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from definitions import DERIVED, GeneMap, ROOT
from renal_scores import score
OUT=ROOT/"Results/three_cohorts"
SEED=902026


def panels(extra=False):
    base=json.loads((DERIVED/"renal_panels.json").read_bytes())
    if extra:
        member=pd.read_csv(DERIVED/"source_membership.tsv",sep="\t",keep_default_na=False)
        for name,label in [("B_cells","B cells"),("CD8","CD8 T cells"),("T_cells","T cells")]:
            v=member[(member.source=="Senbabaoglu_S1") & (member["set"]==label) & (member.in_source_rnaseq=="YES")]
            base[name]=sorted(set(v.approved)-{""})
    return base


def map_matrix(d):
    gm=GeneMap()
    labels=[gm.resolve(str(x))[0] for x in d.index]
    d=d.set_axis(labels)
    return d.loc[d.index!=""].groupby(level=0,sort=True).mean()


def score_matrix(x, sets, ref=None, transform="none", batch=48):
    a=x.to_numpy(dtype=float,copy=False)
    assert np.isfinite(a).all() and x.index.is_unique and x.columns.is_unique
    if ref is None: ref=np.ones(a.shape[1],dtype=bool)
    if transform=="logCPM":
        a=np.log2(1+1e6*a/a.sum(axis=0))
    elif transform=="log1p": a=np.log2(1+a)
    positions={k:x.index.get_indexer(x.index.intersection(v)) for k,v in sets.items()}
    rankscores={k:np.empty(a.shape[1]) for k in sets}
    for start in range(0,a.shape[1],batch):
        ranks=rankdata(a[:,start:start+batch],axis=0)
        for k,ix in positions.items():
            assert len(ix)>0,k
            rankscores[k][start:start+batch]=score(ranks,ix)
    methods={"ssGSEA":rankscores,"centered_mean":{},"z_mean":{}}
    covered=[]
    for k,ix in positions.items():
        m=a[ix,:]
        center=m[:,ref].mean(axis=1)
        sd=m[:,ref].std(axis=1,ddof=1)
        diff=m-center[:,None]
        methods["centered_mean"][k]=diff.mean(axis=0)
        active=sd>0
        methods["z_mean"][k]=(diff[active]/sd[active,None]).mean(axis=0) if active.any() else np.full(a.shape[1],np.nan)
        covered.append((k,len(sets[k]),len(ix),int(active.sum()),",".join(sorted(set(sets[k])-set(x.index[ix])))))
    frame=pd.concat([pd.DataFrame(cols,index=x.columns).assign(method=meth) for meth,cols in methods.items()])
    frame.index.name="sample"
    return frame.reset_index(),pd.DataFrame(covered,columns=["panel","defined","mapped","variable","missing"])


def rho(a,b):
    ra=rankdata(a);rb=rankdata(b)
    return np.corrcoef(ra,rb)[0,1] if ra.std()>0 and rb.std()>0 else np.nan


def bootcorr(x,y):
    a=np.column_stack([x,y]);a=a[np.isfinite(a).all(axis=1)]
    rng=np.random.default_rng(SEED);ix=rng.integers(0,len(a),(1000,len(a)))
    v=rankdata(a[ix],axis=1);v-=v.mean(axis=1,keepdims=True)
    den=np.sqrt(np.sum(v[:,:,0]**2,axis=1)*np.sum(v[:,:,1]**2,axis=1))
    r=np.divide(np.sum(v[:,:,0]*v[:,:,1],axis=1),den,out=np.full(len(den),np.nan),where=den>0)
    return (len(a),rho(*a.T),*np.nanquantile(r,[.025,.975]))


def partial(x,y,controls):
    a=np.column_stack([x,y,*controls]); a=a[np.isfinite(a).all(axis=1)]
    ranked=rankdata(a,axis=0)
    design=np.column_stack([np.ones(len(a)),ranked[:,2:]])
    e=ranked[:,:2]-design@np.linalg.lstsq(design,ranked[:,:2],rcond=None)[0]
    return len(a),np.corrcoef(e.T)[0,1]

