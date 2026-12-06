"""Construct and lock P2 reference signatures before endpoint access.

Only signature IDs and gene symbols are read from the discovery membership
table. Do not import any scoring/endpoint module into this script.
"""
import argparse
import hashlib
import json
import re
import unicodedata
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from definitions import GeneMap, ROOT

OLD = ROOT / "Data/raw/R05/reference_access"
REF = ROOT / "Data/raw/R06/P2_core"
OUT = ROOT / "Data/derived/round06/P2"
S5 = ROOT / "Literature/Charoentong2017/mmc2.xlsx"
DISC = ROOT / "Results/round04/T3/members.tsv.gz"
HGNC = ROOT / "Data/raw/HGNC/hgnc_complete_set.txt"
PROTOCOL = ROOT / "Protocol/r05_P2.md"
URLS = {
    "MCP_S1.xlsx":"https://media.springernature.com/full/springer-static/esm/art%3A10.1186%2Fs13059-016-1070-5/MediaObjects/13059_2016_1070_MOESM1_ESM.xlsx",
    "DICE_author.xml":"https://pmc-oa-opendata.s3.amazonaws.com/PMC6289654.1/PMC6289654.1.xml",
    "LM22_author.xml":"https://pmc-oa-opendata.s3.amazonaws.com/PMC4739640.1/PMC4739640.1.xml",
    "IRIS_GSE22886.txt":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE22886&targ=gsm&form=text&view=quick",
    "GSE4527.txt":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4527&targ=gsm&form=text&view=quick",
    "EMEXP750.sdrf.txt":"https://ftp.ebi.ac.uk/biostudies/fire/E-MEXP-/750/E-MEXP-750/Files/E-MEXP-750.sdrf.txt",
}
R05_FILES = ["LM22_OA.xlsx","MCPcounter_genes.txt","DICE_mean_tpm_merged.csv",
             "DICE_CD4_NAIVE.csv","DICE_CD4_STIM.csv","DICE_CD8_NAIVE.csv","DICE_CD8_STIM.csv"]


def digest(path):
    with path.open("rb") as h:
        return hashlib.file_digest(h,"sha256").hexdigest()


def normal(s):
    s=unicodedata.normalize("NFKD",str(s))
    return re.sub("[^a-z0-9]","",s.encode("ascii","ignore").decode().lower().replace(".cel",""))


def tab(rows,name):
    d=rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
    d.to_csv(OUT/name,sep="\t",index=False)


def geo_records():
    samples={}
    for name in ["IRIS_GSE22886.txt","GSE4527.txt"]:
        for b in (REF/name).read_text(encoding="utf-8").split("^SAMPLE = ")[1:]:
            lines=b.splitlines();samples[lines[0].strip()]="; ".join(
                l.split(" = ",1)[1] for l in lines if l.startswith(("!Sample_title = ","!Sample_characteristics_ch1 = ",
                "!Sample_source_name_ch1 = ","!Sample_treatment_protocol_ch1 = ","!Sample_growth_protocol_ch1 = ")))
    return samples


def target_witness(ids):
    s5=pd.read_excel(S5,header=2,dtype=str).fillna("")
    witnesses=defaultdict(set)
    for _,r in s5.iterrows():
        token=r["Sample ID"].strip()
        if not token:continue
        for k in {normal(token),*(normal(g) for g in re.findall(r"GSM\d+",token,re.I))}:
            witnesses[k].add("Charoentong S5: "+token)
    return {s:" | ".join(sorted(witnesses.get(normal(s),set()))) for s in ids}


def dice(sets,meta,samples,gm):
    h=pd.read_csv(HGNC,sep="\t",dtype=str).fillna("")
    h=h[(h.status=="Approved")&h.ensembl_gene_id.ne("")]
    ens=h[~h.ensembl_gene_id.duplicated(keep=False)].set_index("ensembl_gene_id").symbol
    ref=pd.read_csv(OLD/"DICE_mean_tpm_merged.csv").set_index("gene",verify_integrity=True)
    non_t=[k for k in ref if not k.startswith("T cell,")]
    assert set(non_t)=={"NK cell, CD56dim CD16+","B cell, naive","Monocyte, classical","Monocyte, non-classical"}
    states={}; alignment=None
    for state in ["CD4_NAIVE","CD4_STIM","CD8_NAIVE","CD8_STIM"]:
        f=pd.read_csv(OLD/f"DICE_{state}.csv")
        ids=f.Feature_name.str.replace(r"\.\d+(?=_|$)","",regex=True)
        syms=f.Additional_annotations.str.split(";").str[0]
        tags=pd.DataFrame({"id":ids,"label":syms}).set_index("id",verify_integrity=True)
        if alignment is None:alignment=tags
        else:pd.testing.assert_frame_equal(alignment,tags)
        cols=f.columns[3:].tolist()
        assert all(c.isdecimal() for c in cols)
        values=f[cols].to_numpy(dtype=float)
        assert np.isfinite(values).all() and values.min()>=0
        states[state]=pd.Series(values.mean(axis=1),index=ids)
        exposure="activated" if state.endswith("_STIM") else "resting"
        for c in cols:
            samples.append(dict(signature="DICE/"+state,role="target",study="Schmiedel_DICE_2018",
                sample_id=state+":"+c,reported_cell_type=state,derivation="FACS-sorted naive "+state[:3]+" T cells",
                condition="CD3/CD28 Dynabeads; 4 h" if exposure=="activated" else "sorted baseline; RNA isolation without stimulation",
                discovery_witness="",sample_scope="public column index within this state; cross-state donor key unavailable"))
        for c in non_t:
            samples.append(dict(signature="DICE/"+state,role="comparator",study="Schmiedel_DICE_2018",
                sample_id="type_mean:"+c,reported_cell_type=c,derivation="published sorted-type mean, equal type weight",
                condition="baseline type reference",discovery_witness="",sample_scope="aggregate column; no donor pairing used"))
    # Match the same expression features across assays. PAR_Y suffix is kept:
    # it cannot overwrite a primary ENSG in the mean TPM matrix.
    feature=alignment.copy()
    feature["in_reference"]=feature.index.isin(ref.index)
    mapped=[];method=[]
    for k,g in zip(feature.index,feature.label):
        if k in ens:
            mapped.append(ens[k]);method.append("HGNC_unique_Ensembl")
        else:
            out,why=gm.resolve(str(g));mapped.append(out);method.append(why)
    feature["approved"]=mapped;feature["mapping"]=method
    feature["retained"]=feature.in_reference & feature.approved.ne("")
    tab(feature.reset_index(),"dice_feature_map.tsv")
    keep=feature[feature.retained].approved
    reference=ref.loc[keep.index,non_t].groupby(keep).sum()
    assert np.isfinite(reference.to_numpy()).all() and reference.min().min()>=0
    baseline=np.log2(reference+1).mean(axis=1)
    ranking=[];qc=[]
    for state,a in states.items():
        target=a.loc[keep.index].groupby(keep).sum()
        delta=np.log2(target+1)-baseline
        rank=pd.DataFrame({"symbol":delta.index,"delta":delta.values,"target_mean_TPM":target.values,
                           "mean_non_T_log2_TPM1":baseline.values})
        rank=rank.sort_values(["delta","symbol"],ascending=[False,True]).reset_index(drop=True)
        rank["rank"]=np.arange(1,len(rank)+1);rank["signature"]="DICE/"+state
        rank["selected"]=(rank.delta>0)&(rank["rank"]<=100)
        keep_genes=rank.loc[rank.selected,"symbol"].tolist()
        sets["DICE/"+state]=keep_genes
        refcol="T cell, "+state[:3]+", naive"+(" [activated]" if state.endswith("STIM") else "")
        released=ref.loc[keep.index,refcol].groupby(keep).sum()
        qc.append(dict(signature="DICE/"+state,public_samples=sum(x["signature"]=="DICE/"+state and x["role"]=="target" for x in samples),
                       common_mapped_genes=len(rank),n_above_zero=int((rank.delta>0).sum()),selected=len(keep_genes),
                       positive_threshold_100=float(rank.iloc[99].delta),
                       separate_mean_release_log_Pearson=np.log2(target+1).corr(np.log2(released+1))))
        ranking.append(rank)
        exposure="activated" if state.endswith("STIM") else "resting"
        meta.append(dict(signature="DICE/"+state,family="DICE",lineage=state[:3]+"_T",
            exposure=exposure,pair_id="DICE_"+state[:3],cluster="Schmiedel_DICE_2018",primary=len(keep_genes)>=80,
            sample_reuse=False,direct_shared_samples=0,comparator_shared_samples=0,
            status="paired" if len(keep_genes)>=80 else "under_80_genes",
            evidence="Authors' DICE recruitment and sorting protocol; independent new donor collections, 91 subjects total with longitudinal collections; public numeric RNA library column IDs are local to each state. Baseline naive T cells were sorted; stimulated aliquots were exposed to anti-CD3/CD28 for 4 h. Paired unit is a lineage signature contrast, not a public donor-level match."))
    ranked=pd.concat(ranking,ignore_index=True)
    ranked.to_csv(OUT/"dice_gene_ranking.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    tab(qc,"dice_build_qc.tsv")


def lm22(sets,meta,samples,gm):
    path=OLD/"LM22_OA.xlsx"
    src=pd.read_excel(path,sheet_name="SuppTable1_Source_Data",dtype=str).iloc[:,:7].dropna(subset=["Population"])
    details=pd.read_excel(path,sheet_name="SuppTable1_Cell_Subset_Details",dtype=str).fillna("")
    details.index=details.iloc[:,1].map(normal)
    deg=pd.read_excel(path,sheet_name="SuppTable1_DEGs",header=2).iloc[:,:23].set_index("22 leukocyte subsets & activation states")
    gep=pd.read_excel(path,sheet_name="SuppTable1_GEP_Matrix",header=13).set_index("Gene symbol").loc[deg.index]
    intensities=gep.iloc[:,2:].to_numpy(dtype=float)
    cols=deg.columns.tolist();assert [normal(c) for c in cols]==[normal(c) for c in gep.columns[2:]]
    labels=src.Population.map(normal);weights=np.array([sum(labels==normal(c)) for c in cols]);assert weights.sum()==len(src)==113
    witnesses=target_witness(set(src["Sample ID"])|set(src["Array sample label"]))
    def w(r):
        return witnesses[r["Sample ID"]] or witnesses[r["Array sample label"]]
    src["witness"]=src.apply(w,axis=1)
    geo=geo_records();sdrf=pd.read_csv(REF/"EMEXP750.sdrf.txt",sep="\t",dtype=str).fillna("")
    sdrf_rows={normal(row.get("Assay Name",row.get("Hybridization Name",""))):row for _,row in sdrf.iterrows()}
    # Labels derived from author-provided sorting/conditioning records, not the DEG patterns.
    eclass={"T cells CD4 memory resting":"resting","T cells CD4 memory activated":"activated",
        "NK cells resting":"resting","NK cells activated":"activated","Macrophages M0":"unknown",
        "Macrophages M1":"activated","Macrophages M2":"activated","Dendritic cells resting":"unknown",
        "Dendritic cells activated":"activated","Mast cells resting":"unknown","Mast cells activated":"activated",
        "Eosinophils":"unknown","Neutrophils":"unknown","T cells gamma delta":"unknown"}
    context={"Dendritic cells resting":"IL-4/GM-CSF monocyte differentiation in culture; comparator is not ex vivo resting",
        "Mast cells resting":"Cord blood cells cultured with SCF/IL-10/IL-6; comparator is not ex vivo resting",
        "Macrophages M0":"Day-7 differentiated monocyte; no documented resting ex vivo macrophage",
        "Eosinophils":"Control and 2-hour source conditions; stimulus/expansion cannot be established for all samples",
        "Neutrophils":"Includes LPS-labelled sample and resting preparations from two studies",
        "T cells gamma delta":"Sorted gamma-delta cells; conditioning not verified for every non-GSM source",
        "T cells regulatory (Tregs)":"FACS CD4+ CD25hi; recorded source identifies regulatory cells but no complete post-sort stimulation history",
    }
    eclass["T cells regulatory (Tregs)"]="unknown"
    audit=[]
    for j,col in enumerate(cols):
        clean=" ".join(col.split())
        sid="LM22/"+clean;group=normal(col);rr=details.loc[group];pos=labels.eq(group)
        use=(deg[col].to_numpy()==1)
        # The DEG indicator is unsigned. Source sample weighting and equal-class
        # centroids must agree about the positive direction in this reconstruction.
        mean_other=(intensities.sum(axis=1)-intensities[:,j])/(len(cols)-1)
        weighted=(intensities@weights-intensities[:,j]*weights[j])/(weights.sum()-weights[j])
        ok=use&(intensities[:,j]>mean_other)&(intensities[:,j]>weighted)
        genes=[]
        for ix in np.flatnonzero(use):
            raw=str(deg.index[ix]);sym,why=gm.resolve(raw,str(gep.iloc[ix]["Entrez ID"]))
            if ok[ix] and sym: genes.append(sym)
            audit.append(dict(signature=sid,original=raw,approved=sym,mapping=why,target_intensity=intensities[ix,j],
                other_mean=mean_other[ix],other_sample_weighted=weighted[ix],positive_both=bool(ok[ix])))
        sets[sid]=sorted(set(genes));assert sets[sid]
        for _,r in src.iterrows():
            sample=r["Sample ID"]; t=details.loc[normal(r.Population)]
            platform_info=geo.get(sample,"")
            if not platform_info and normal(sample) in sdrf_rows:
                rec=sdrf_rows[normal(sample)]
                platform_info="; ".join(str(v) for k,v in rec.items() if k.startswith(("Characteristics","Factor Value","Source Name")))
            samples.append(dict(signature=sid,role="target" if normal(r.Population)==group else "comparator",
                study=r["Data set"],sample_id=sample,reported_cell_type=r["Array sample label"],
                derivation=str(t.iloc[4])+"; markers: "+str(t.iloc[5]),condition=platform_info or r["Array sample label"],
                discovery_witness=r.witness,sample_scope="LM22 source row; other-subset samples used in DEG contrast"))
        pairline=next((s for s,pat in [("memory_CD4_T","CD4 memory"),("NK","NK cells"),("DC","Dendritic cells"),("mast","Mast cells")] if pat in clean),None)
        primary_src=src[pos]
        target_reuse=int(primary_src.witness.ne("").sum());reference_reuse=int(src[~pos].witness.ne("").sum())
        assert reference_reuse>0
        meta.append(dict(signature=sid,family="LM22",lineage=pairline or clean,
            exposure=eclass.get(clean,"resting"),pair_id="LM22_"+pairline if pairline else "",
            cluster="Newman_LM22_2015",primary=False,sample_reuse=True,direct_shared_samples=target_reuse,
            comparator_shared_samples=reference_reuse,status="excluded_discovery_sample_reuse",
            evidence="LM22 Table S1 target samples and all-other-subsets discovery contrast. "
                     +context.get(clean,str(rr.iloc[4]))+". Binary S1 DEG calls are unsigned; positive candidate members separately checked against S1 centroids."))
    tab(audit,"lm22_positive_direction.tsv")


def mcp(sets,meta,samples,gm):
    p=REF/"MCP_S1.xlsx"
    s1=pd.read_excel(p,sheet_name="Table S1",header=1,dtype=str).iloc[:,:4].dropna(subset=["Sample.ID"])
    hierarchy=pd.read_excel(p,sheet_name="Table S13",header=None)
    nodes={"T cells":"T cells","CD8 T cells":"CD8 T cells","Cytotoxic lymphocytes":"Cytotoxic","B lineage":"B_derived",
           "NK cells":"NK cells","Monocytic lineage":"Monocyte_derived","Myeloid dendritic cells":"Myeloid Dendritic Cells",
           "Neutrophils":"Neutrophils","Endothelial cells":"Vessels","Fibroblasts":"Fibroblast"}
    w=target_witness(s1["Sample.ID"])
    table=pd.read_csv(OLD/"MCPcounter_genes.txt",sep="\t",dtype=str).fillna("")
    assert set(table["Cell population"])==set(nodes) and len(s1)==s1["Sample.ID"].nunique()==1936
    for col,node in nodes.items():
        sid="MCPcounter/"+col
        g=table[table["Cell population"]==col]
        sets[sid]=sorted({gm.resolve(r["HUGO symbols"],r.ENTREZID)[0] for _,r in g.iterrows()}-{""})
        matches=hierarchy[hierarchy.iloc[:,1].eq(node)]
        assert len(matches)==1
        role_map=dict(zip(hierarchy.iloc[1,2:],matches.iloc[0,2:].astype(int)))
        target_reuse=comp_reuse=0
        for sample_id,study,reported,phenotype in s1.itertuples(index=False,name=None):
            # Table S13 uses the name of this tissue node for the cell lines
            # recoded in S1; all of them are explicit negative controls for MCP.
            role=role_map[phenotype]
            flag=w[sample_id]
            target_reuse+=int(role==1 and bool(flag));comp_reuse+=int(role==0 and bool(flag))
            samples.append(dict(signature=sid,role={1:"target",0:"comparator",-1:"excluded_mixed"}[role],
                study=study,sample_id=sample_id,reported_cell_type=phenotype,derivation="MCP S1 discovery; S13 node="+node,
                condition=reported,discovery_witness=flag,sample_scope="S1 reported phenotype/source description"))
        assert comp_reuse>0
        exp="activated" if col=="Fibroblasts" else "unknown"
        reason=("All five fibroblast source series comprise primary cultures or established cultured lines; includes different drug conditions."
                if exp=="activated" else "Positive samples span conditioning, lineage or incompletely documented protocols; no verified matched activated and ex vivo resting signature pair.")
        meta.append(dict(signature=sid,family="MCPcounter",lineage=col,exposure=exp,
            pair_id="",cluster="Becht_MCP_2016",primary=False,sample_reuse=True,direct_shared_samples=target_reuse,
            comparator_shared_samples=comp_reuse,status="excluded_discovery_sample_reuse",
            evidence="Discovery Table S1 and positive/negative/excluded phenotype assignment in Table S13. "+reason))


def main(fetch=False):
    OUT.mkdir(exist_ok=True,parents=True);REF.mkdir(exist_ok=True,parents=True)
    for name,url in URLS.items():
        if not (REF/name).is_file():
            if not fetch:raise FileNotFoundError(REF/name)
            r=requests.get(url,timeout=(15,75));r.raise_for_status()
            (REF/name).write_bytes(r.content)
    old=pd.read_csv(ROOT/"Protocol/r05_P2_access.tsv",sep="\t").set_index("file")
    for name in R05_FILES:
        assert digest(OLD/name)==old.loc[name,"sha256"],name
    # pandas does not materialize the other columns (including GO annotation)
    # from this database; codes/term memberships are not consulted.
    prior=pd.read_csv(DISC,sep="\t",usecols=["signature","approved"],dtype=str,keep_default_na=False)
    dindex=defaultdict(list)
    for k,g in prior.groupby("signature"):
        dindex[frozenset(g.approved)-{""}].append(k)
    assert prior.signature.nunique()==648  # Two of the 650 source entries had zero mapped members.
    sets={}; meta=[]; samples=[]; gm=GeneMap()
    dice(sets,meta,samples,gm);lm22(sets,meta,samples,gm);mcp(sets,meta,samples,gm)
    for r in meta:
        genes=sets[r["signature"]]
        r["members"]=len(genes)
        r["identical_discovery_members"]="|".join(dindex.get(frozenset(genes),[]))
        if r["identical_discovery_members"]:
            r["primary"]=False;r["status"]="excluded_identical_or_reused"
    d=pd.DataFrame(meta)
    for pair,g in d[d.family.eq("DICE")].groupby("pair_id"):
        if len(g)!=2 or g.primary.sum()!=2:
            d.loc[g.index,"primary"]=False
            d.loc[g.index,"status"]="incomplete_pair"
    d["eligible_for_endpoint"]=(~d.sample_reuse)&d.identical_discovery_members.eq("")&d.exposure.ne("unknown")
    assert d.signature.is_unique and set(sets)==set(d.signature)
    d=d.sort_values(["family","signature"]).reset_index(drop=True)
    tab(d,"core_metadata.tsv")
    (OUT/"core_sets.json").write_text(json.dumps(dict(sorted(sets.items())),indent=2)+"\n",encoding="utf-8")
    detail=pd.DataFrame(samples)
    detail.to_csv(OUT/"core_reference_samples.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    outputs=["core_sets.json","core_metadata.tsv","core_reference_samples.tsv.gz","dice_build_qc.tsv",
             "dice_gene_ranking.tsv.gz","dice_feature_map.tsv","lm22_positive_direction.tsv"]
    input_paths=[PROTOCOL,HGNC,S5,DISC,ROOT/"Source code/definitions.py",Path(__file__).resolve(),
                 *[OLD/n for n in R05_FILES],*[REF/n for n in URLS]]
    record={"inputs":{f.relative_to(ROOT).as_posix():digest(f) for f in input_paths},
            "outputs":{f:digest(OUT/f) for f in outputs},"reference_sources":URLS,
            "primary":sorted(d.loc[d.primary,"signature"]),"independent_primary_clusters":int(d.loc[d.primary,"cluster"].nunique()),
            "endpoint_access":"none; discovery membership imported with usecols signature,approved only"}
    lock=OUT/"core_blind_lock.json"
    if lock.exists():
        if json.loads(lock.read_bytes())!=record: raise ValueError("Blind lock changed; preserve existing lock and version any source change")
    else:lock.write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
    print(d.groupby(["family","status"]).size().to_string())
    print("Independent primary clusters:",record["independent_primary_clusters"])


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--fetch",action="store_true");main(ap.parse_args().fetch)
