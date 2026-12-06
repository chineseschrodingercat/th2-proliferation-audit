"""Rebuild the 2016 intersection and distinguish score releases and clinical endpoints."""
import gzip
import hashlib
import io
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import rankdata

from definitions import LIT,RAW,GeneMap
from three_cohort_common import OUT,map_matrix,panels,score_matrix,bootcorr,partial
from renal_scores import score

base=RAW/"Sen2016"
out=OUT/"Sen2016"


def published():
    ws=load_workbook(LIT/"Senbabaoglu2016/MOESM2.xlsx",read_only=True,data_only=True)["Table S2"]
    rows={r[0]:r[1:] for r in ws.iter_rows(min_row=9,max_row=37,values_only=True) if r[0]}
    d=pd.DataFrame(rows).set_index("TUMOR SAMPLES")
    return d[d["Cell type/Tumor type"]=="KIRC"][["Th2 cells","B cells","CD8 T cells","T cells"]].astype(float).rename(
        columns={"Th2 cells":"Th2_full","B cells":"B_cells","CD8 T cells":"CD8","T cells":"T_cells"})


def firehose(gm):
    path=base/"KIRC_RSEM_20150204.tar.gz"
    assert hashlib.md5(path.read_bytes()).hexdigest() in (base/"KIRC_RSEM_20150204.md5").read_text()
    with tarfile.open(path) as t:
        m=next(m for m in t if m.name.endswith(".data.txt"))
        d=pd.read_csv(io.BytesIO(t.extractfile(m).read()),sep="\t",skiprows=[1],index_col=0)
    d=d.loc[:,[c for c in d if c[13:15]=="01"]]
    d.columns=d.columns.str[:12];assert d.columns.is_unique
    labels=[gm.resolve(*str(k).rsplit("|",1))[0] for k in d.index]
    d=d.set_axis(labels);return d[d.index!=""].groupby(level=0).mean()


def load_mafs():
    path=base/"KIRC_20150204_mafs.tar.gz"
    assert hashlib.md5(path.read_bytes()).hexdigest() in (base/"KIRC_20150204_mafs.md5").read_text()
    rows=[]
    with tarfile.open(path) as t:
        for m in t:
            if not m.name.endswith(".maf.txt"):continue
            patient=Path(m.name).name[:12]
            d=pd.read_csv(t.extractfile(m),sep="\t",comment="#",dtype=str)
            assert d.empty or d.Tumor_Sample_Barcode.str[:12].eq(patient).all()
            mut=d[d.Variant_Classification.eq("Missense_Mutation")]
            n=len(mut.drop_duplicates(["Chromosome","Start_position","Reference_Allele","Tumor_Seq_Allele2"]))
            rows.append((patient,len(d),len(mut),n))
    return pd.DataFrame(rows,columns=["patient","maf_rows","raw_missense_rows","missense"]).set_index("patient",verify_integrity=True)


def prepare_tcga(sets):
    gm=GeneMap();native=published();rsem=firehose(gm)
    mab=load_mafs()
    c=pd.read_excel(base/"kirc2013_clinical.xlsx").set_index("TCGA Sample Code",verify_integrity=True)
    ids=sorted(set(c.index)&set(rsem.columns)&set(mab.index))
    assert len(ids)==415
    audit=pd.DataFrame(index=sorted(set(c.index)|set(rsem.columns)|set(mab.index)))
    for key,ix in [("firehose_rsem",rsem.columns),("mutation_assayed",mab.index),("marker_clinical",c.index),("original_intersection",ids)]:
        audit[key]=audit.index.isin(ix)
    audit.to_csv(out/"tcga_inclusion.tsv",sep="\t",index_label="patient")
    xena=pd.read_csv(base/"KIRC_HiSeqV2_PANCAN.gz",sep="\t",index_col=0)
    xena=xena.loc[:,[x for x in xena if x[13:15]=="01"]]
    s1=pd.read_excel(LIT/"Senbabaoglu2016/MOESM2.xlsx",sheet_name="Table S1",header=2)
    original_names={"Th2_full":"Th2 cells","B_cells":"B cells","CD8":"CD8 T cells","T_cells":"T cells"}
    ranks=rankdata(xena.values,axis=0)
    xn=pd.DataFrame(index=xena.columns)
    raw_pair=native[native.index.str.endswith("-01")].copy()
    raw_pair.index=raw_pair.index.str[:12]
    raw_pair=raw_pair.join(mab,how="inner")
    raw_pair.to_csv(out/"figure3b_KIRC_published_scores_mutations.tsv",sep="\t",index_label="patient")
    pd.DataFrame([bootcorr(raw_pair.Th2_full,raw_pair.missense)],
        columns="n rho lower95 upper95".split()).to_csv(out/"figure3b_KIRC_summary.tsv",sep="\t",index=False)
    for name,label in original_names.items():
        allgs=s1.loc[s1["Cell type"].eq(label) & s1["in RNA-SEQ"].eq("YES"),"Symbol"].dropna().unique()
        found=xena.index.intersection(allgs);xn[name]=score(ranks,xena.index.get_indexer(found))
    # Dataset-normalized ssGSEA differs by a positive scaling constant. Rank and affine checks retain the original values.
    scor,cov=score_matrix(rsem,sets,transform="log1p")
    cov.to_csv(out/"TCGA_panel_coverage.tsv",sep="\t",index=False)
    local=scor[scor.method.eq("ssGSEA")].set_index("sample").drop(columns="method")
    validation=[];allval=[]
    for release,vals in [("UCSC_PANCAN_native",xn),("Firehose_RSEM",local.set_axis(local.index+"-01"))]:
        for name in original_names:
            d=pd.concat([native[name].rename("author"),vals[name].rename("rebuilt")],axis=1,join="inner").dropna()
            slope,offset=np.polyfit(d.rebuilt,d.author,1)
            residual=d.author-(slope*d.rebuilt+offset)
            validation.append((release,name,*bootcorr(d.author,d.rebuilt),d.author.corr(d.rebuilt),
                               slope,offset,np.sqrt(np.mean(residual**2))))
            allval.append(d.assign(release=release,panel=name).rename_axis("sample").reset_index())
    pd.DataFrame(validation,columns="release panel n spearman lo hi pearson affine_slope affine_intercept affine_RMSE".split()).to_csv(out/"score_agreement.tsv",sep="\t",index=False)
    pd.concat(allval).to_csv(out/"score_identity.tsv",sep="\t",index=False)
    frame=local.loc[ids].join(mab)
    prim=native.loc[native.index.str.endswith("-01"),"Th2_full"]
    assert prim.index.str[:12].is_unique
    frame["author_Th2"]=prim.set_axis(prim.index.str[:12]).reindex(ids)
    frame["days_composite"]=pd.to_numeric(c["Max Follwup"],errors="coerce")
    frame["event_composite"]=c["Composite Vital Status"].map({"DECEASED":1,"LIVING":0})
    frame["age"]=pd.to_numeric(c["Age at Diagnosis"],errors="coerce")
    frame["stage"]=c["Tumor Stage"].astype(str).str.extract(r"(?i)stage\s+(IV|III|II|I)")[0].str.upper()
    cdr=pd.read_excel(base/"TCGA_CDR.xlsx",sheet_name="TCGA-CDR").query("type=='KIRC'").set_index("bcr_patient_barcode",verify_integrity=True)
    frame["days_DSS"]=pd.to_numeric(cdr["DSS.time"],errors="coerce")
    frame["event_DSS"]=pd.to_numeric(cdr.DSS,errors="coerce")
    pur=pd.read_csv(base/"absolute.tsv",sep="\t");pur=pur[pur.array.str[13:15]=="01"].set_index(pur.loc[pur.array.str[13:15]=="01","array"].str[:12],verify_integrity=True)
    frame["purity"]=pur.purity
    frame["histologic_tumor_nuclei"]=pd.to_numeric(c["Tumor Nuclei"],errors="coerce")/100
    frame.to_csv(out/"tcga_scores_endpoints.tsv",sep="\t",index_label="patient")
    allrho=[]
    for name in ["author_Th2","Th2_full","Th2_candidate8","Th2_remaining","E2F_TARGETS"]:
        d=frame[[name,"missense","purity"]+([] if name=="E2F_TARGETS" else ["E2F_TARGETS"])].dropna()
        for adj in [[],["purity"]]+([["E2F_TARGETS"],["E2F_TARGETS","purity"]] if name!="E2F_TARGETS" else []):
            a=d[[name,"missense",*adj]].to_numpy()
            controls=[d[k] for k in adj]; n,point=partial(d[name],d.missense,controls)
            rng=np.random.default_rng(902026);boot=[]
            for _ in range(1000):
                v=a[rng.integers(0,n,n)]
                boot.append(partial(v[:,0],v[:,1],list(v[:,2:].T))[1])
            allrho.append((name,"+".join(adj) or "none_same_patients",n,point,*np.quantile(boot,[.025,.975])))
        q=frame[[name,"missense"]].dropna()
        allrho.append((name,"none_all",*bootcorr(q[name],q.missense)))
    pd.DataFrame(allrho,columns="score adjustment n rho lower95 upper95".split()).to_csv(out/"missense_correlations.tsv",sep="\t",index=False)


def prepare_sato(sets):
    # Official Agilent platform uses the same 026652 probe identifiers as the deposited ADF.
    raw=pd.read_csv(base/"Sato_expr.tsv",sep="\t",low_memory=False)
    platform=(base/"GPL13497_platform.soft").read_text(encoding="utf-8",errors="replace")
    assert "026652" in platform and "!platform_table_begin" in platform.lower()
    section=platform.split("!platform_table_begin",1)[1].split("!platform_table_end",1)[0].strip()
    ann=pd.read_csv(io.StringIO(section),sep="\t",dtype=str,keep_default_na=False).set_index("ID")
    gm=GeneMap()
    lookup={k:gm.resolve(str(sym),str(eid))[0] for k,sym,eid in zip(ann.index,ann["GENE_SYMBOL"],ann["GENE"])}
    samples=[c for c in raw if c.startswith("ccRCC-")]
    assert len(samples)==101
    names=raw["REF"].map(lookup).fillna("")
    mat=raw[samples].set_axis(names)
    mat=mat[mat.index!=""].groupby(level=0).mean()
    scores,cov=score_matrix(mat,sets);cov.to_csv(out/"SATO_panel_coverage.tsv",sep="\t",index=False)
    s=scores[scores.method.eq("ssGSEA")].set_index("sample").drop(columns="method")
    clinical=pd.read_excel(base/"Sato2013_Table1.xlsx",header=1).set_index("sample ID").loc[s.index]
    s["time_months"]=pd.to_numeric(clinical["observation period (month)"],errors="coerce")
    s["event_public"]=clinical.outcome.map({"dead":1,"alive":0})
    s["age"]=pd.to_numeric(clinical.Age,errors="coerce")
    s["stage_reported"]=clinical["Stage at diagnosis"]
    s.to_csv(out/"sato_scores_endpoints.tsv",sep="\t",index_label="patient")
    probes=pd.DataFrame({"probe":raw.REF,"SystematicName":raw.SystematicName,"approved":names})
    probes.to_csv(out/"sato_probe_audit.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})


if __name__=="__main__":
    out.mkdir(exist_ok=True,parents=True)
    sets=panels(extra=True);prepare_tcga(sets);prepare_sato(sets)

