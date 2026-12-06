"""Directly pair real bulk profiles with the authors' cell annotations and raw UMI counts."""
import io
import tarfile

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import rankdata

from definitions import RAW,GeneMap
from three_cohort_common import OUT,SEED,panels,map_matrix,score_matrix,bootcorr,partial,rho

out=OUT/"Wu"
base=RAW/"GSE176078"


def main():
    out.mkdir(exist_ok=True,parents=True)
    sets=panels(extra=True)
    mat=pd.read_csv(next(base.glob("*bulkRNA*")),sep="\t",index_col=0)
    # Use original library totals for CPM even if a source feature cannot be mapped.
    mapped=map_matrix(mat)
    bulk=np.log2(1+1e6*mapped.div(mat.sum(axis=0),axis=1))
    scores,cov=score_matrix(bulk,sets)
    cov.to_csv(out/"bulk_coverage.tsv",sep="\t",index=False)
    scores.to_csv(out/"real_bulk_scores.tsv",sep="\t",index=False)
    with tarfile.open(next(base.glob("*.tar.gz")),"r:gz") as t:
        by={m.name.rsplit("/",1)[-1]:m for m in t.getmembers() if m.isfile()}
        def table(name,**kwargs):
            return pd.read_csv(io.BytesIO(t.extractfile(by[name]).read()),**kwargs)
        md=table("metadata.csv",index_col=0)
        genes=table("count_matrix_genes.tsv",sep="\t",header=None).iloc[:,0]
        barcodes=table("count_matrix_barcodes.tsv",sep="\t",header=None).iloc[:,0]
        X=mmread(t.extractfile(by["count_matrix_sparse.mtx"])).tocsr()
    assert X.shape==(len(genes),len(barcodes)) and md.index.is_unique and barcodes.is_unique
    assert set(md.index)==set(barcodes);md=md.loc[barcodes]
    assert md.index.str.split("_").str[0].equals(pd.Index(md["orig.ident"])) or (md.index.str.split("_").str[0].to_numpy()==md["orig.ident"].values).all()
    depth=np.asarray(X.sum(axis=0)).ravel()
    md["matrix_umi"]=depth
    md["umi_difference"]=depth-md.nCount_RNA.to_numpy()
    gm=GeneMap(); labels=np.array([gm.resolve(str(x))[0] for x in genes])
    panel_umi={}
    cover=[]
    for name,gs in sets.items():
        ix=np.flatnonzero(np.isin(labels,gs))
        panel_umi[name]=np.asarray(X[ix,:].sum(axis=0)).ravel()
        present=set(labels[ix]);cover.append((name,len(gs),len(present),",".join(sorted(set(gs)-present))))
    pd.DataFrame(cover,columns=["panel","defined","measured","missing"]).to_csv(out/"sc_coverage.tsv",sep="\t",index=False)
    assert np.array_equal(panel_umi["Th2_full"],panel_umi["Th2_candidate8"]+panel_umi["Th2_remaining"])
    single={gene:np.asarray(X[np.flatnonzero(labels==gene),:].sum(axis=0)).ravel()
            for gene in sets["Th2_full"]}
    assert np.array_equal(np.sum(list(single.values()),axis=0),panel_umi["Th2_full"])
    md["group"]=md.celltype_major.replace({"Cancer Epithelial":"Malignant","CAFs":"Stromal","PVL":"Stromal"})
    tminor={"Cycling T-cells","T cells CD4+","T cells CD8+"}
    md.loc[md.celltype_minor.isin(tminor),"group"]="T_cells"
    md.loc[md.celltype_minor.isin(["NK cells","NKT cells"]),"group"]="NK_NKT"
    refs=[];sources=[];gene_sources=[]
    for sample in sorted(md["orig.ident"].unique()):
        ids=np.flatnonzero(md["orig.ident"].eq(sample).to_numpy())
        sub=md.iloc[ids]; n=len(ids)
        mal=ids[sub.celltype_major.eq("Cancer Epithelial").to_numpy()]
        subtypes=sub.subtype.dropna().unique()
        assert len(subtypes)==1
        record=dict(sample=sample,paired=sample in mat.columns,subtype=subtypes[0],cells=n,
            malignant_cells=len(mal),matrix_umi=int(depth[ids].sum()),
            different_library_totals=int(sub.umi_difference.ne(0).sum()),max_abs_umi_difference=int(sub.umi_difference.abs().max()),
            malignant_fraction=len(mal)/n,T_fraction=sub.celltype_minor.isin(tminor).mean(),
            CD4_fraction=sub.celltype_minor.eq("T cells CD4+").mean(),CD8_fraction=sub.celltype_minor.eq("T cells CD8+").mean(),
            B_fraction=sub.celltype_major.eq("B-cells").mean(),cycling_in_malignant=sub.celltype_minor.eq("Cancer Cycling").sum()/len(mal) if len(mal) else np.nan)
        for k in ("E2F_TARGETS","G2M_CHECKPOINT"):
            record["malignant_"+k]=1e4*panel_umi[k][mal].sum()/depth[mal].sum() if len(mal) else np.nan
        refs.append(record)
        for group in sorted(md.group.unique()):
            mask=ids[sub.group.eq(group).to_numpy()]
            for gene,a in single.items():
                total=a[ids].sum()
                gene_sources.append((sample,record["paired"],group,gene,int(a[mask].sum()),int(total),
                                     a[mask].sum()/total if total else np.nan))
            for k in ["Th2_full","Th2_candidate8","Th2_remaining"]:
                total=panel_umi[k][ids].sum()
                sources.append((sample,record["paired"],group,k,len(mask),depth[mask].sum(),panel_umi[k][mask].sum(),total,
                    panel_umi[k][mask].sum()/total if total else np.nan))
    refs=pd.DataFrame(refs)
    assert len(refs)==26 and refs.paired.sum()==24 and set(mat.columns)<=set(refs["sample"])
    refs.to_csv(out/"sc_patient_measurements.tsv",sep="\t",index=False)
    src=pd.DataFrame(sources,columns="sample paired group panel cells group_UMI panel_UMI total_panel_UMI fraction".split())
    np.testing.assert_allclose(src.groupby(["sample","panel"]).fraction.sum(),1)
    src.to_csv(out/"source_fractions.tsv",sep="\t",index=False)
    pd.DataFrame(gene_sources,columns="sample paired group gene gene_UMI all_gene_UMI fraction".split()).to_csv(
        out/"gene_source_fractions.tsv",sep="\t",index=False)
    merged=scores.merge(refs[refs.paired],on="sample",validate="many_to_one")
    comparisons=[];delta=[];partials=[]
    for method,d in merged.groupby("method"):
        for k in ["Th2_full","Th2_candidate8","Th2_remaining","T_cells","CD8","B_cells"]:
            comparisons_ref=(["malignant_E2F_TARGETS","malignant_G2M_CHECKPOINT","cycling_in_malignant",
                             "malignant_fraction","T_fraction","CD4_fraction"] if k.startswith("Th2") else
                             [{"T_cells":"T_fraction","B_cells":"B_fraction","CD8":"CD8_fraction"}[k]])
            for measure in comparisons_ref:
                comparisons.append((method,k,measure,*bootcorr(d[k],d[measure])))
            if not k.startswith("Th2"):continue
            subset=d.dropna(subset=["malignant_E2F_TARGETS","CD4_fraction",k])
            a=subset[[k,"malignant_E2F_TARGETS","CD4_fraction"]].to_numpy()
            rng=np.random.default_rng(SEED);ix=rng.integers(0,len(a),(1000,len(a)))
            dif=rho(a[:,0],a[:,1])-rho(a[:,0],a[:,2])
            reps=[rho(v[:,0],v[:,1])-rho(v[:,0],v[:,2]) for v in a[ix]]
            delta.append((method,k,len(a),dif,*np.nanquantile(reps,[.025,.975])))
            subtype=pd.get_dummies(subset.subtype,drop_first=True,dtype=float)
            for measure,other in [("malignant_E2F_TARGETS","CD4_fraction"),("CD4_fraction","malignant_E2F_TARGETS")]:
                for label,controls in [("other_and_malignant_fraction",[subset[other],subset.malignant_fraction]),
                                       ("other_fraction_and_subtype",[subset[other],subset.malignant_fraction,*[subtype[c] for c in subtype]])]:
                    partials.append((method,k,measure,label,*partial(subset[k],subset[measure],controls)))
    for name,rows,cols in [
        ("correlations",comparisons,"method panel reference patients rho lower95 upper95"),
        ("paired_difference",delta,"method panel patients rho_E2F_minus_CD4 lower95 upper95"),
        ("partial_correlations",partials,"method panel target adjustment patients partial_rho")]:
        pd.DataFrame(rows,columns=cols.split()).to_csv(out/(name+".tsv"),sep="\t",index=False)
    print("Wu",len(md),len(refs),int(refs.paired.sum()),"paired tumours",flush=True)

if __name__=="__main__":main()

