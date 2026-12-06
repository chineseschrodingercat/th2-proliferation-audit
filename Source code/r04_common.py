import json
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize_scalar
from scipy.stats import chi2, rankdata, t
from definitions import ROOT, RAW, DERIVED, GeneMap, NONIMMUNE
from r04_fetch import BASE

OUT=ROOT/"Results/round04"
WORK=ROOT/"Data/derived/round04"
for d in (OUT,WORK):d.mkdir(exist_ok=True,parents=True)
SEED=902026
P=json.loads((DERIVED/"renal_panels.json").read_bytes())
CORE={k:P[k] for k in ["Th2_full","Th2_candidate8","Th2_remaining","E2F_TARGETS"]}
LABELS=list(CORE)

def family_sets():
    a=pd.read_csv(DERIVED/"source_membership.tsv",sep="\t",keep_default_na=False)
    a=a[(a.source.eq("Bindea_S1")&~a["set"].isin(NONIMMUNE))|a.source.isin(["Charoentong_S6","PanImmune"])]
    gm=GeneMap()
    fam={f+"|"+n:sorted(set(g.approved)-{""}) for (f,n),g in a.groupby(["source","set"])}
    xx=pd.read_csv(WORK/"xCell_author_members.tsv",sep="\t")
    for name,g in xx.groupby("id"):
        fam["xCell|"+name]=sorted({gm.resolve(s)[0] for s in g.gene}-{""})
    return fam

def design(genes,sets):
    pos={s:i for i,s in enumerate(genes)}
    r=[];c=[]
    for i,gs in enumerate(sets.values()):
        jj=[pos[g] for g in gs if g in pos];r.extend([i]*len(jj));c.extend(jj)
    m=sparse.csr_matrix((np.ones(len(r)),(r,c)),shape=(len(sets),len(genes)))
    return m,np.asarray(m.sum(axis=1)).ravel()

def score_sets(frame,sets,center=True):
    m,k=design(frame.index,sets);a=frame.to_numpy(dtype=float,copy=False);n=len(a)
    out=np.empty((len(sets),a.shape[1]));avg=(m@a)/np.where(k[:,None]>0,k[:,None],np.nan)
    if center:avg=avg-avg.mean(axis=1,keepdims=True)
    for j in range(0,a.shape[1],48):
        rr=rankdata(a[:,j:j+48],axis=0);w=rr**.25
        with np.errstate(invalid="ignore",divide="ignore"):
            out[:,j:j+48]=(m@(rr*w))/(m@w)-(n*(n+1)/2-m@rr)/(n-k[:,None])
    return out,avg,k

def random_sets(expr,templates,exclude,seed,fallback=None):
    rng=np.random.default_rng(seed); means=expr.mean(axis=1)
    bins=pd.qcut(means.rank(method="first"),10,labels=False)
    ok=~expr.index.isin(exclude)&expr.std(axis=1).gt(0)
    pool={i:expr.index[ok&(bins==i)].to_numpy() for i in range(10)}
    out={};full=templates["Th2_full"];rest=templates["Th2_remaining"]
    seen={tuple(sorted(rest))}
    while len(out)<1000:
        genes=tuple(sorted(rng.choice(full,len(rest),replace=False)))
        if genes not in seen:out[f"del_{len(out):04d}"]=genes;seen.add(genes)
    for label,gs in [("match26",full),("match18",rest)]:
        target=CORE["Th2_full" if label=="match26" else "Th2_remaining"]
        target_bins=[int(bins[g]) if g in bins else int(fallback[g]) for g in target]
        groups=pd.Series(target_bins).value_counts().sort_index()
        for i in range(1000):
            out[f"{label}_{i:04d}"]=[str(g) for j,number in groups.items() for g in rng.choice(pool[j],number,replace=False)]
    return out

def re_meta(e,se):
    e=np.asarray(e,float);v=np.asarray(se,float)**2;keep=np.isfinite(e)&np.isfinite(v)&(v>0)
    e=e[keep];v=v[keep];k=len(e)
    if k<2:return {"k":k}
    def loss(tau):
        w=1/(v+tau);mu=np.average(e,weights=w)
        return np.log(v+tau).sum()+np.log(w.sum())+sum(w*(e-mu)**2)
    fit=minimize_scalar(loss,bounds=(0,max(np.var(e)*30,1)),method="bounded",options={"xatol":1e-12})
    tau=fit.x if loss(fit.x)<loss(0) else 0
    w=1/(v+tau);mu=np.average(e,weights=w);se_=1/np.sqrt(w.sum())
    w0=1/v;Q=sum(w0*(e-np.average(e,weights=w0))**2)
    hk=np.sqrt(sum(w*(e-mu)**2)/(k-1))*se_*t.ppf(.975,k-1)
    return dict(k=k,estimate=mu,se=se_,lo=mu-1.96*se_,hi=mu+1.96*se_,HK_lo=mu-hk,HK_hi=mu+hk,
                tau2=tau,Q=Q,Q_p=chi2.sf(Q,k-1),I2=max(0,(Q-k+1)/Q)*100 if Q else 0)

