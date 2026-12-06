"""Score provenance-blinded held-out signatures under the frozen round-five P2 plan."""
import json,re
import numpy as np
import pandas as pd
from scipy.stats import rankdata,t
from r04_common import CORE,BASE,WORK as OLD,score_sets,GeneMap,family_sets
from r06_inputs import ROOT,WORK,OUT,PROTOCOL,freeze,verify_lock

REF=WORK/"P2"
DEST=OUT/"P2"
E2F=set(CORE["E2F_TARGETS"])
CANDIDATE=set(CORE["Th2_candidate8"])

def load_panels():
    sets={};annotations=[]
    for label in ("core","c7"):
        data=json.loads((REF/(label+"_sets.json")).read_text(encoding="utf-8-sig"))
        info=pd.read_csv(REF/(label+"_metadata.tsv"),sep="\t",dtype=str,keep_default_na=False).set_index("signature",verify_integrity=True)
        assert set(data)<=set(info.index) and not set(data)&set(sets)
        use=info.loc[list(data)]
        if "eligible_for_endpoint" in use:
            use=use[use.eligible_for_endpoint.str.lower().isin(["true","1","yes"])]
        annotations.append(use);sets.update({k:sorted(set(data[k])) for k in use.index})
    meta=pd.concat(annotations,verify_integrity=True)
    meta["primary"]=meta.primary.str.lower().isin(["true","1","yes"])
    old={frozenset(v) for v in family_sets().values()}
    for k,gs in sets.items():
        if not gs or frozenset(gs) in old:raise ValueError(f"Empty or identical discovery signature: {k}")
    assert set(meta.exposure)<=set(["activated","resting","progenitor","unknown"])
    return sets,meta

def compose(sets,meta):
    # Keep a common control for all primary comparisons. Register both reference definitions.
    primary=list(meta.index[meta.primary]);common=E2F-set().union(*(set(sets[k]) for k in primary))
    targets={};comparisons=[];by_members={}
    def add(genes):
        code=tuple(sorted(genes))
        if not code:return None
        if code not in by_members:
            key="S"+str(len(by_members));by_members[code]=key;targets[key]=list(code)
        return by_members[code]
    for key,gs in sets.items():
        gs=set(gs)
        for version,test in [("whole",gs),("without_candidate8",gs-CANDIDATE)]:
            for name,ref in [("common",common),("signature_disjoint",E2F-gs)]:
                chosen=("common" if len(common)>=30 and not gs&common else "signature_disjoint")
                comparisons.append((key,version,name,name==chosen,add(test),add(ref),len(test),len(ref),len(test&ref)))
    return targets,pd.DataFrame(comparisons,columns="signature version ref chosen score_key ref_key genes reference_genes overlap".split()),common

def depmap():
    kept=pd.read_csv(ROOT/"Results/round04/T4/DepMap_selection.tsv",sep="\t").query("decision=='include'").set_index("ModelID")
    raw=pd.read_csv(BASE/"DepMap24Q4/expression.csv",index_col=0).loc[kept.index].T
    gm=GeneMap();symbols=[]
    for s in raw.index:
        m=re.fullmatch(r"(.*) \((\d+)\)",s);symbols.append(gm.resolve(*m.groups())[0] if m else "")
    raw.index=symbols;raw=raw[raw.index!=""].dropna().groupby(level=0).mean()
    return raw,kept.OncotreeLineage

def domain(frame,panels,comparisons,splits,domain_name,rows,verify):
    score,_,measured=score_sets(frame,panels);loc={k:i for i,k in enumerate(panels)}
    for label,index in splits.items():
        n=len(index);ranks=rankdata(score[:,index],axis=1);ranks-=ranks.mean(1,keepdims=True)
        sd=np.linalg.norm(ranks,axis=1,keepdims=True)
        ranks=np.divide(ranks,sd,out=np.full_like(ranks,np.nan),where=sd>0)
        for row in comparisons.itertuples():
            if row.score_key is None or row.ref_key is None:
                m=nr=0;rho=np.nan
            else:
                i,j=loc[row.score_key],loc[row.ref_key];m,nr=int(measured[i]),int(measured[j])
                ok=n>=5 and m>=.8*row.genes and nr>=.8*row.reference_genes
                rho=float(ranks[i]@ranks[j]) if ok else np.nan
                # Direct rank correlation on original scores, independent of the matrix dot implementation.
                if ok and row.chosen and row.version=="whole":
                    vc=pd.Series(score[i,index]).corr(pd.Series(score[j,index]),method="spearman")
                    if np.isfinite(rho):verify.append(abs(rho-vc))
            rows.append((domain_name,label,n,row.signature,row.version,row.ref,row.chosen,row.genes,m,row.reference_genes,nr,row.overlap,rho))

def contrasts(summary,meta):
    delta=[]
    for (version,ref),sub in summary.groupby(["version","ref_analysis"]):
        sub=sub.set_index("signature").join(meta[["family","lineage","exposure","pair_id","cluster","primary"]])
        for (family,ident),p in sub[sub.pair_id.ne("")].groupby(["family","pair_id"]):
            if not {"activated","resting"}<=set(p.exposure):continue
            if len(p)!=2 or p.cluster.nunique()!=1:raise ValueError(f"Unresolved duplicate or source cluster: {family}, {ident}")
            a=p[p.exposure=="activated"].iloc[0];b=p[p.exposure=="resting"].iloc[0]
            delta.append((version,ref,family,ident,a.cluster,bool(a.primary and b.primary),a.name,b.name,a.tcga-b.tcga,a.depmap-b.depmap,a.GO_fraction-b.GO_fraction))
    paired=pd.DataFrame(delta,columns="version ref_analysis family pair_id cluster primary activated resting tcga_delta depmap_delta GO_delta".split())
    paired.to_csv(DEST/"paired_contrasts.tsv",sep="\t",index=False)
    clusters=[];summaries=[];loco=[]
    for (ver,ref),p in paired.groupby(["version","ref_analysis"]):
        for group,ss in [("primary",p[p.primary]),("C7_contrast_sensitivity",p[p.family.str.contains("C7|ImmuneSig",case=False,regex=True)])]:
            for endpoint in ["tcga_delta","depmap_delta","GO_delta"]:
                d=ss.dropna(subset=[endpoint]);cm=d.groupby("cluster")[endpoint].mean();K=len(cm)
                est=cm.mean() if K else np.nan;half=t.ppf(.975,K-1)*cm.std(ddof=1)/np.sqrt(K) if K>=2 else np.nan
                lo,hi=est-half,est+half
                verdict=("not_estimable" if K<2 else ("pass" if lo>0 and est>=.2 else "not_passed")) if endpoint=="tcga_delta" and group=="primary" else ""
                summaries.append((group,ver,ref,endpoint,len(d),K,est,lo,hi,verdict))
                for name,v in cm.items():
                    clusters.append((group,ver,ref,endpoint,name,int((d.cluster==name).sum()),v))
                    loco.append((group,ver,ref,endpoint,name,K-1,cm.drop(name).mean()))
    pd.DataFrame(summaries,columns="population version ref_analysis endpoint pairs clusters estimate lower95 upper95 decision".split()).to_csv(DEST/"cluster_comparison.tsv",sep="\t",index=False)
    pd.DataFrame(clusters,columns="population version ref_analysis endpoint cluster pairs mean_delta".split()).to_csv(DEST/"source_clusters.tsv",sep="\t",index=False)
    pd.DataFrame(loco,columns="population version ref_analysis endpoint omitted remaining estimate".split()).to_csv(DEST/"leave_one_source_out.tsv",sep="\t",index=False)
    strata=[]
    sub=summary[(summary.version=="whole")&(summary.ref_analysis=="chosen")].set_index("signature").join(meta[["family","lineage","cluster","exposure","pair_id","primary"]])
    for (family,lineage),d in sub[sub.pair_id.eq("")].groupby(["family","lineage"]):
        for state in ["activated","progenitor"]:
            for ep in ["tcga","depmap","GO_fraction"]:
                vals=d.groupby(["exposure","cluster"])[ep].mean().dropna()
                a=vals.get(state,pd.Series(dtype=float));b=vals.get("resting",pd.Series(dtype=float))
                strata.append((family,lineage,state,ep,len(a),len(b),a.mean()-b.mean() if len(a) and len(b) else np.nan))
    pd.DataFrame(strata,columns="family lineage compared_to_resting endpoint source_clusters_exposed source_clusters_resting stratified_delta".split()).to_csv(DEST/"unpaired_strata.tsv",sep="\t",index=False)
    secondary=[];source_rows=[]
    if "secondary_pair_id" in meta:
        annotated=meta[meta.secondary_pair_id.fillna("").ne("")]
        for (ver,ref),s in summary.groupby(["version","ref_analysis"]):
            tab=s.set_index("signature")
            for pair,d in annotated.groupby("secondary_pair_id"):
                if set(d.exposure)!={"progenitor","resting"}:continue
                assert len(d)==2 and d.cluster.nunique()==1
                p=d.index[d.exposure=="progenitor"][0];r=d.index[d.exposure=="resting"][0]
                for ep in ["tcga","depmap","GO_fraction"]:
                    secondary.append((ver,ref,pair,d.cluster.iloc[0],p,r,ep,tab.at[p,ep]-tab.at[r,ep]))
    sec=pd.DataFrame(secondary,columns="version ref_analysis secondary_pair_id cluster progenitor resting endpoint delta".split())
    sec.to_csv(DEST/"progenitor_contrasts.tsv",sep="\t",index=False)
    for keys,d in sec.groupby(["version","ref_analysis","endpoint"]):
        means=d.groupby("cluster").delta.mean().dropna();n=len(means)
        mu=means.mean();half=t.ppf(.975,n-1)*means.std(ddof=1)/np.sqrt(n) if n>=2 else np.nan
        source_rows.append((*keys,d.delta.notna().sum(),n,mu,mu-half,mu+half))
    pd.DataFrame(source_rows,columns="version ref_analysis endpoint pairs clusters estimate lower95 upper95".split()).to_csv(DEST/"progenitor_source_summary.tsv",sep="\t",index=False)

def calculate():
    verify_lock(PROTOCOL/"r06_P2_exposure_lock.json")
    sets,meta=load_panels();panels,comparisons,common=compose(sets,meta);DEST.mkdir(exist_ok=True,parents=True)
    (DEST/"E2F_common.txt").write_text("\n".join(sorted(common))+"\n")
    comparisons.drop(columns=["score_key","ref_key"]).to_csv(DEST/"reference_coverage_design.tsv",sep="\t",index=False)
    rows=[];verify=[]
    for p in sorted((OLD/"pan").glob("*.npz")):
        with np.load(p) as z:frame=pd.DataFrame(np.log2(1+z["x"]),index=z["genes"],columns=z["patients"])
        domain(frame,panels,comparisons,{p.stem:np.arange(frame.shape[1])},"TCGA",rows,verify)
    dx,lineages=depmap();splits={k:dx.columns.get_indexer(v.index) for k,v in lineages.groupby(lineages)}
    domain(dx,panels,comparisons,splits,"DepMap",rows,verify)
    tbl=pd.DataFrame(rows,columns="domain cohort n signature version ref chosen defined measured E2F_defined E2F_measured overlap rho".split())
    tbl.to_csv(DEST/"cohort_measures.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    gm=GeneMap();go={gm.resolve(k)[0] for k in json.loads((BASE/"MSigDB/GOBP_CELL_CYCLE.json").read_bytes())["GOBP_CELL_CYCLE"]["geneSymbols"]}-{""}
    alltbl=pd.concat([tbl.assign(ref_analysis=tbl.ref),tbl[tbl.chosen].assign(ref_analysis="chosen")])
    summary=[]
    for (s,v,ref),d in alltbl.groupby(["signature","version","ref_analysis"]):
        a=d.loc[d.domain=="TCGA","rho"].dropna();b=d.loc[d.domain=="DepMap","rho"].dropna()
        genes=set(sets[s])-(CANDIDATE if v=="without_candidate8" else set())
        summary.append((s,v,ref,len(genes),len(genes&go),len(genes&go)/len(genes) if genes else np.nan,len(a),a.median() if len(a)>=25 else np.nan,len(b),b.median() if len(b)>=10 else np.nan))
    ss=pd.DataFrame(summary,columns="signature version ref_analysis genes GO_genes GO_fraction cancers tcga lineages depmap".split())
    ss.join(meta[["family","lineage","exposure","cluster","primary"]],on="signature").to_csv(DEST/"signature_endpoints.tsv",sep="\t",index=False)
    contrasts(ss,meta)
    assert len(verify) and max(verify)<1e-12
    (DEST/"verification.json").write_text(json.dumps({"independently_checked_correlations":len(verify),"max_error":max(verify),"common_E2F_size":len(common),"primary_signatures":int(meta.primary.sum())},indent=2)+"\n")
if __name__=="__main__":calculate()
