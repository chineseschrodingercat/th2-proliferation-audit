"""Cell-type origins and paired reference comparisons using patient units."""
import itertools
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr
from r04_common import *

F=OUT/"T3";D=OUT/"T4";F.mkdir(exist_ok=True);D.mkdir(exist_ok=True)
COHORTS=["renal","breast","CRC","LUAD"]
def paired_diff(frame,key,ref,other):
    d=frame[[key,ref,other]].dropna()
    if len(d)<5 or (d.nunique()<2).any():return dict(n=len(d),rho_prolif=np.nan,rho_cell=np.nan,delta=np.nan,se=np.nan,lo=np.nan,hi=np.nan)
    a=d.values; p=spearmanr(a,axis=0).statistic
    ix=np.random.default_rng(SEED).integers(0,len(a),size=(1000,len(a)))
    z=rankdata(a[ix],axis=1);z-=z.mean(axis=1,keepdims=True)
    with np.errstate(invalid="ignore",divide="ignore"):
        z/=np.sqrt((z*z).sum(axis=1,keepdims=True));r=(z[:,:,0]*(z[:,:,1]-z[:,:,2])).sum(axis=1)
    return dict(n=len(a),rho_prolif=p[0,1],rho_cell=p[0,2],delta=p[0,1]-p[0,2],
                se=np.nanstd(r,ddof=1),lo=np.nanquantile(r,.025),hi=np.nanquantile(r,.975))
def sets_info(fam):
    go=set(json.loads((BASE/"MSigDB/GOBP_CELL_CYCLE.json").read_bytes())["GOBP_CELL_CYCLE"]["geneSymbols"])
    gm=GeneMap();go={gm.resolve(g)[0] for g in go}-{""}
    eight=set(P["Th2_candidate8"]);tagged=go|eight
    inventory=pd.read_csv(DERIVED/"panimmune_inventory.tsv",sep="\t").set_index("SetName")
    nonimmune={"Adipocytes","Astrocytes","Chondrocytes","Endothelial cells","Epithelial cells","Erythrocytes","Fibroblasts","HSC","Hepatocytes","Keratinocytes","MEP","MPP","MSC","Megakaryocytes","Melanocytes","Mesangial cells","Myocytes","Neurons","Osteoblast","Pericytes","Platelets","Preadipocytes","Sebocytes","Skeletal muscle","Smooth muscle","ly Endothelial cells","mv Endothelial cells"}
    rows=[]
    for key,lst in fam.items():
        f,name=key.split("|",1);g=set(lst);src=inventory.Source.get(name,"unlisted") if f=="PanImmune" else f
        kind=(f!="PanImmune" or src=="Bindea" and name not in {"Lymph vessels","Blood vessels","Normal mucosa","SW480 cancer cells"}) and not (f=="xCell" and name.split("%")[0] in nonimmune)
        rows.append((key,f,name,src,len(g),len(g&go),len(g&eight),len(g&go)/len(g) if g else np.nan,",".join(sorted(g&tagged)),kind))
    return pd.DataFrame(rows,columns="signature family source_name provenance mapped n_GO_cycle n_candidate8 cycle_fraction tagged identity_signature".split()).set_index("signature"),tagged
def main():
    fam=family_sets(); sets={**CORE,**fam}
    summary=[];sources=[];diffs=[]
    for cohort in COHORTS:
        md=pd.read_csv(D/(cohort+"_patient_qc.tsv"),sep="\t",index_col=0)
        matrices={g:pd.read_csv(WORK/"sc"/f"{cohort}_{g}.tsv.gz",sep="\t",index_col=0) for g in ["all","T","mal"]}
        allx=matrices["all"];patients=allx.columns
        assert list(patients)==list(md.index.astype(str))
        md.index=md.index.astype(str)
        m,count=design(allx.index,sets);total=m@allx.values;mal=m@matrices["mal"].values;T=m@matrices["T"].values
        with np.errstate(divide="ignore",invalid="ignore"):
            mf=mal/total;tf=T/total
        for i,(key,gs) in enumerate(sets.items()):
            ok=count[i]>=.8*len(gs) and len(gs)>0
            for j,patient in enumerate(patients):
                sources.append((cohort,patient,key,int(count[i]),len(gs),bool(ok),int(total[i,j]),int(mal[i,j]),int(T[i,j]),mf[i,j],tf[i,j]))
            summary.append((cohort,key,int(np.isfinite(mf[i]).sum()),bool(ok),np.nanmedian(mf[i]) if np.isfinite(mf[i]).any() else np.nan,
                np.nanmedian(tf[i]) if np.isfinite(tf[i]).any() else np.nan,int(np.sum(tf[i]<=.2)),int(np.sum(tf[i]<.5))))
        es,_,_=score_sets(np.log2(1+1e6*allx.div(md.loc[patients,"all_library_UMI"],axis=1)),CORE)
        s=pd.DataFrame(es.T,index=patients,columns=CORE)
        s["malignant_E2F"]=1e4*matrices["mal"].reindex(P["E2F_TARGETS"]).sum()/md.mal_library_UMI.replace(0,np.nan)
        s["CD4_fraction"]=np.where(md.CD4_available,md.CD4/md.cells,np.nan);s["T_fraction"]=md["T"]/md.cells
        s["cycling_fraction"]=np.where(md.cycling_available,md.cycling/md.malignant.replace(0,np.nan),np.nan)
        s.to_csv(D/(cohort+"_scores_refs.tsv"),sep="\t",index_label="patient")
        for panel,ref,other in itertools.product(list(CORE)[:3],["malignant_E2F","cycling_fraction"],["CD4_fraction","T_fraction"]):
            diffs.append(dict(cohort=cohort,panel=panel,prolif_ref=ref,cell_ref=other,**paired_diff(s,panel,ref,other)))
    dt=pd.DataFrame(diffs);dt.to_csv(D/"paired_differences.tsv",sep="\t",index=False)
    pooled=[dict(panel=p,prolif_ref=r,cell_ref=c,**re_meta(d.delta,d.se)) for (p,r,c),d in dt.groupby(["panel","prolif_ref","cell_ref"])]
    pd.DataFrame(pooled).to_csv(D/"pooled.tsv",sep="\t",index=False)
    ds=pd.DataFrame(summary,columns="cohort signature n valid_coverage malignant_median T_median n_nonT_ge80 n_nonT_gt50".split())
    ds.to_csv(F/"cell_source_summary.tsv",sep="\t",index=False)
    pd.DataFrame(sources,columns="cohort patient signature measured defined valid_coverage total_UMI malignant_UMI T_UMI malignant_fraction T_fraction".split()).to_csv(F/"patient_sources.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    info,tagged=sets_info(fam)
    fc=pd.read_csv(F/"family_corr.tsv",sep="\t").query("method=='ssGSEA'").groupby("signature").rho
    info["cancers_valid"]=fc.count();info["median_rho"]=fc.median()
    eligible=ds[(ds.valid_coverage)&(ds.n>0)]
    for cohort in COHORTS:
        info[cohort+"_malignant"]=eligible[eligible.cohort==cohort].set_index("signature").malignant_median
    fields=[c+"_malignant" for c in COHORTS]
    info["cohorts_valid"]=info[fields].count(axis=1);info["median_malignant"]=info[fields].median(axis=1)
    info["numeric_flag"]=(info.median_rho>=.5)&(info.median_malignant>.5)&(info.cohorts_valid>=2)
    info["mechanism_flag"]=info.numeric_flag&info.identity_signature&info.tagged.ne("")
    genes=sorted(set().union(*(set(gs) for gs in fam.values())));mat,_=design(genes,fam)
    inter=(mat@mat.T).toarray().astype(int);size=inter.diagonal();den=size[:,None]+size[None,:]-inter
    for f,v in [("intersection",inter),("jaccard",np.divide(inter,den,out=np.zeros_like(den,dtype=float),where=den>0))]:
        pd.DataFrame(v,index=fam,columns=fam).to_csv(F/(f+".tsv.gz"),sep="\t",compression={"method":"gzip","mtime":0})
    tagmat=mat[:,[g in tagged for g in genes]]
    edges=((tagmat@tagmat.T).toarray()>0)|((inter==size[:,None])&(inter==size[None,:])&(inter>0))
    groups=[]
    for tag in ["numeric_flag","mechanism_flag"]:
        ix=np.flatnonzero(info[tag].values);labels=np.array([],dtype=int)
        if len(ix):_,labels=connected_components(sparse.csr_matrix(edges[np.ix_(ix,ix)]),directed=False)
        info[tag+"_component"]=pd.Series({info.index[j]:int(l)+1 for j,l in zip(ix,labels)},dtype=float)
        for label,block in info[info[tag]].groupby(tag+"_component"):
            groups.append((tag,label,",".join(sorted(set(block.family))),len(block),";".join(block.index)))
    info.to_csv(F/"signature_metrics.tsv",sep="\t")
    pd.DataFrame(groups,columns="filter component families n members".split()).to_csv(F/"source_components.tsv",sep="\t",index=False)
if __name__=="__main__":main()

