"""Build three original primary-tumor, lineage-unselected UMI cohorts for round six."""
import argparse
import gzip
import hashlib
import io
import json
import re
import tarfile
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import sparse
from scipy.io import mmread

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "Data/raw/R06"
BASE = ROOT / "Data/derived/round06/input"
ACC = {"HCC":"GSE149614","HNSCC":"GSE181919","PDAC":"GSE242230"}
PMC = {"HCC":"PMC9357016","HNSCC":"PMC9958029","PDAC":"PMC10587349"}
GEO_OBJECTS = {
    "HCC":["HCC.metadata.updated.txt.gz","HCC.scRNAseq.S71915.count.txt.gz"],
    "HNSCC":["Barcode_metadata.txt.gz","UMI_counts.txt.gz"],
    "PDAC":["RAW.tar","annotations.txt.gz"],
}
RATIONALE = {
    "HCC":"Lu et al., doi:10.1038/s41467-022-32283-3. Ten HCC patients contribute one fresh surgically resected primary tumor each. The preparation described in Methods dissociated tumor tissue, passed it through 70/40-micron strainers and used cell suspension for droplet 3-prime 10x sequencing. Sorted macrophages were used in a distinct functional assay. Keep site=Tumor; exclude non-tumor liver, portal vein tumor thrombus and metastatic lymph node. Apply the authors' 53-cluster annotation from Supplementary Data 3, including twelve malignant clusters and a mastocyte cluster inside the broad Myeloid directory. Hepatocyte clusters C29 and C49 and cholangiocytes C45 are retained in OTHER.",
    "HNSCC":"Choi et al., doi:10.1038/s41467-023-36691-x. Primary head-and-neck SCC surgical tissues processed with Human Tumor Dissociation Kit and 10x Chromium 3-prime v2. No lineage selection reported for the expression cohort; the PBMC immunophenotyping experiment is separate. Use tissue.type=CA and patient.id. Exclude leukoplakia, normal tissue and lymph node. Separate author-annotated Malignant.cells and non-malignant Epithelial.cells. The T.cells label does not resolve NK or T subsets. Myocytes are retained as OTHER because no vascular identity is annotated.",
    "PDAC":"Storrs et al., doi:10.1038/s41698-023-00455-z. Twenty-five treatment-naive time-of-diagnosis primary pancreatic endoscopic ultrasound fine-needle biopsies were submitted; 24 have adenocarcinoma pathology, and wu07 has adenosquamous pathology in the GEO sample record. Use the 24 verified adenocarcinomas. Tissue was washed, mechanically/enzymatically dissociated, then directly loaded on the 10x 5-prime platform without lineage sorting. Biopsy sampling can differ from surgical resections. Retain authored tumor_primary/eusfnb, filtered=False cell inventory. Normal Epithelial is assigned OTHER using the specific field even when cell_type=Malignant. GEO deposits the 25 patient-indexed biopsies, separate from the surgical samples described in the paper.",
}


def digest(p):
    with p.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def urls(cohort):
    a=ACC[cohort]
    geo=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}"
    refs={a+"_"+f:f"{geo}/suppl/{a}_{f}" for f in GEO_OBJECTS[cohort]}
    refs[a+"_family.soft.gz"]=f"{geo}/soft/{a}_family.soft.gz"
    pm=PMC[cohort]
    refs["original_article.xml"]=f"https://pmc-oa-opendata.s3.amazonaws.com/{pm}.1/{pm}.1.xml"
    if cohort=="HCC":
        fn="41467_2022_32283_MOESM3_ESM.zip"
        refs[fn]=f"https://pmc-oa-opendata.s3.amazonaws.com/{pm}.1/{fn}"
    if cohort=="PDAC":
        refs["filelist.txt"]=f"{geo}/suppl/filelist.txt"
    return refs


def acquire(cohort):
    raw=RAW/cohort
    raw.mkdir(parents=True,exist_ok=True)
    files=urls(cohort)
    def fetch(item):
        name,url=item
        p=raw/name
        if not p.is_file():
            part=p.with_name(p.name+".download")
            for attempt in range(3):
                try:
                    with requests.get(url,stream=True,timeout=(18,100)) as r:
                        r.raise_for_status()
                        with part.open("wb") as h:
                            for chunk in r.iter_content(2**20):
                                h.write(chunk)
                        if r.headers.get("Content-Length") and not r.headers.get("Content-Encoding"):
                            assert part.stat().st_size==int(r.headers["Content-Length"])
                    part.replace(p)
                    break
                except (requests.RequestException,AssertionError):
                    if attempt==2:raise
                    time.sleep(2)
        return dict(path=name,bytes=p.stat().st_size,sha256=digest(p),source_url=url)
    with ThreadPoolExecutor(4) as ex: records=list(ex.map(fetch,files.items()))
    manifest=raw/"source_manifest.tsv"
    if manifest.is_file():
        old=pd.read_csv(manifest,sep="\t").set_index("path").sha256.to_dict()
        for r in records:
            assert old.get(r["path"],r["sha256"])==r["sha256"],r["path"]
    pd.DataFrame(records).to_csv(manifest,sep="\t",index=False)
    return raw


def group_metadata(cohort,raw):
    a=ACC[cohort]
    blocks=gzip.open(raw/(a+"_family.soft.gz"),"rt",encoding="utf8",errors="replace").read().split("^SAMPLE = ")[1:]
    sample_records=[]
    for block in blocks:
        title=re.search(r"^!Sample_title = (.*)$",block,re.M)[1].strip()
        fields={k:v.strip() for k,v in re.findall(r"^!Sample_characteristics_ch1 = ([^:]+): (.*)$",block,re.M)}
        keep_keys={"pathology","tissue","tumor location","hpv status","disease stage","patient","tumor","subsite"}
        sample_records.append({"gsm":block.splitlines()[0].strip(),"title":title,
                               **{k:v for k,v in fields.items() if k in keep_keys}})
    records=pd.DataFrame(sample_records)
    records.to_csv(raw/"specimen_identity.tsv",index=False,sep="\t")
    if cohort=="PDAC":
        d=pd.read_csv(raw/f"{a}_annotations.txt.gz",sep="\t").set_index("cell_id",verify_integrity=True)
        d["sample"]=d.sample_id
        d["patient"]=d.sample_id
        pathology=dict(zip(records.title.str.split(",").str[0],records.pathology))
        assert set(d.sample_id)==set(pathology)
        d["histology"]=d.sample_id.map(pathology)
        d["source_filter"]=d.tissue_type.astype(str)+"/"+d.dataset.astype(str)+"/"+d.histology+"/QC_filtered="+d.filtered.astype(str)
        keep=d.tissue_type.eq("tumor_primary")&d.dataset.eq("eusfnb")&d.filtered.eq(False)&d.histology.eq("Adenocarcinoma")
        assert d.loc[~d.filtered,"cell_type_specific"].notna().all()
        assert d.loc[d.filtered,"cell_type"].isna().all()
        d["label"]=d.cell_type_specific.fillna("unassigned").str.strip()
        mapping={"NK/T cell":"TNK","B cell":"BP","Plasma":"BP","Monocyte/DC":"MY","Mast":"GR",
                 "Fibroblast":"SV","Stellate":"SV","Endothelial":"SV","Malignant":"MAL",
                 "Platelets":"OTHER","Erythrocyte":"OTHER","Acinar":"OTHER"}
        d["group"]=d.cell_type.map(mapping)
        d.loc[d.label.eq("Normal Epithelial"),"group"]="OTHER"
        assert set(d.loc[d.group.eq("MAL"),"label"])=={"Malignant - Classical","Malignant - Basal"}
    elif cohort=="HNSCC":
        d=pd.read_csv(raw/f"{a}_Barcode_metadata.txt.gz",sep="\t")
        assert d.index.is_unique and not isinstance(d.index,pd.RangeIndex)
        d["sample"]=d["sample.id"]
        d["patient"]=d["patient.id"]
        d["source_filter"]=d["tissue.type"]
        d["label"]=d["cell.type"].str.strip()
        keep=d.source_filter.eq("CA")
        d["group"]=d.label.map({"T.cells":"TNK","B_Plasma.cells":"BP","Macrophages":"MY","Dendritic.cells":"MY",
            "Mast.cells":"GR","Endothelial.cells":"SV","Fibroblasts":"SV","Malignant.cells":"MAL",
            "Epithelial.cells":"OTHER","Myocytes":"OTHER"})
    else:
        d=pd.read_csv(raw/f"{a}_HCC.metadata.updated.txt.gz",sep="\t").set_index("Cell",verify_integrity=True)
        with zipfile.ZipFile(raw/"41467_2022_32283_MOESM3_ESM.zip") as z:
            table=pd.read_excel(io.BytesIO(z.read("SupplementaryData/Supplementary Data 3.xlsx")),header=None)
        tab=table[table.iloc[:,0].astype(str).str.match(r"^C\d+$")].copy()
        assert len(tab)==53
        anno=dict(zip(tab.iloc[:,0].astype(str),tab.iloc[:,2].astype(str).str.strip()))
        cluster="C"+d["res.3"].astype(str)
        d["label"]=cluster.map(anno)
        assert d.label.notna().all()
        d["source_filter"]=d.site
        keep=d.site.eq("Tumor")
        d["group"]=d.celltype.map({"B":"BP","T/NK":"TNK","Myeloid":"MY","Endothelial":"SV","Fibroblast":"SV","Hepatocyte":"OTHER"})
        d.loc[d.label.isin(["pro-metastatic hepatocyte","pro-tumorigenic hepatocyte"]),"group"]="MAL"
        d.loc[d.label.eq("mastocyte"),"group"]="GR"
        assert len(set(cluster[d.group=="MAL"]))==12 and set(cluster[d.group=="GR"])=={"C53"}
    d["selected"]=keep
    assert d.loc[keep,["label","patient","group","sample"]].notna().all().all()
    assert d.index.is_unique
    return d


def dense_gz(path,meta,cohort):
    with gzip.open(path,"rb") as source:
        header=source.readline().rstrip().decode("utf8").split("\t")
        # R's writer used periods in the expression headers, hyphens in the release annotation.
        if cohort=="HNSCC":
            header=[re.sub(r"\.(\d+)$",r"-\1",v) for v in header]
        ids=pd.Index(header)
        assert ids.is_unique and set(ids)==set(meta.index)
        keep=meta.reindex(ids).selected.to_numpy()
        chosen=meta.loc[ids[keep]].copy()
        blocks=[];block=[];genes=[];full_umi=0;retained_umi=0
        for line in source:
            name,data=line.rstrip(b"\r\n").split(b"\t",1)
            row=np.fromstring(data,sep="\t",dtype=np.int32)
            assert len(row)==len(ids) and row.min()>=0
            full_umi+=row.sum(dtype=np.int64)
            target=row[keep];retained_umi+=target.sum(dtype=np.int64)
            genes.append(name.decode("utf8"))
            block.append(target)
            if len(block)==64:
                blocks.append(sparse.csr_matrix(np.stack(block)));block=[]
        if block:blocks.append(sparse.csr_matrix(np.stack(block)))
        X=sparse.vstack(blocks,format="csr")
        assert int(X.sum(dtype=np.int64))==int(retained_umi)
        return X,chosen,pd.DataFrame({"gene":genes}),dict(raw_matrix_barcodes=len(ids),all_input_matrix_UMI=int(full_umi))


def matrix_archive(raw,meta):
    count=[];chosen=[];features0=None;files=[]
    with tarfile.open(raw/"GSE242230_RAW.tar","r:") as tar:
        members={m.name.rsplit("/",1)[-1]:m for m in tar.getmembers() if m.isfile()}
        for sample,sub in meta.groupby("sample",sort=True):
            mtx=next(f for f in members if f.endswith(f"_{sample}_matrix.mtx.gz"))
            prefix=mtx[:-len("matrix.mtx.gz")]
            def read_table(fn):
                with gzip.GzipFile(fileobj=tar.extractfile(members[prefix+fn])) as h:
                    return pd.read_csv(h,sep="\t",header=None,keep_default_na=False,dtype=str)
            bar=pd.Index(sample+"_"+read_table("barcodes.tsv.gz").iloc[:,0])
            features=read_table("features.tsv.gz")
            assert features.shape[1]>=2 and bar.is_unique and sub.index.isin(bar).all()
            if features0 is None:features0=features
            else:pd.testing.assert_frame_equal(features,features0)
            with gzip.GzipFile(fileobj=tar.extractfile(members[mtx])) as h:
                matrix=mmread(h).tocsc()
            assert matrix.shape==(len(features),len(bar)) and np.issubdtype(matrix.dtype,np.integer)
            assert (matrix.data>=0).all()
            sel=sub[sub.selected]
            indices=bar.get_indexer(sel.index)
            x=matrix[:,indices].astype(np.int32)
            count.append(x);chosen.append(sel)
            files.append(dict(sample=sample,input_barcodes=len(bar),in_annotation=len(sub),kept=len(sel),
                              raw_UMI=int(matrix.sum(dtype=np.int64)),kept_UMI=int(x.sum(dtype=np.int64))))
    f=features0.iloc[:,:2].set_axis(["ensembl","gene"],axis=1)
    flow=pd.DataFrame(files)
    return sparse.hstack(count,format="csr"),pd.concat(chosen),f[["gene","ensembl"]],flow


def make(cohort):
    raw=acquire(cohort)
    dest=BASE/cohort;dest.mkdir(parents=True,exist_ok=True)
    meta=group_metadata(cohort,raw)
    if cohort=="PDAC":
        X,cells,features,barcode_flow=matrix_archive(raw,meta)
        barcode_flow.to_csv(raw/"matrix_to_annotation.tsv",sep="\t",index=False)
        extra=dict(raw_matrix_barcodes=int(barcode_flow.input_barcodes.sum()),all_input_matrix_UMI=int(barcode_flow.raw_UMI.sum()))
    else:
        xname="GSE149614_HCC.scRNAseq.S71915.count.txt.gz" if cohort=="HCC" else "GSE181919_UMI_counts.txt.gz"
        X,cells,features,extra=dense_gz(raw/xname,meta,cohort)
    total=int(X.sum(dtype=np.int64))
    assert total>0 and X.shape==(len(features),len(cells)) and cells.index.is_unique and cells.patient.nunique()>=5
    assert set(cells.index)==set(meta.index[meta.selected])
    assert set(cells.group)>={"TNK","BP","MAL","SV"} and set(cells.group)<=set(["TNK","BP","MY","GR","SV","MAL","OIMM","OTHER"])
    assert int(X.data.min())>0 and features.gene.astype(str).str.len().min()>0
    kept=cells[["patient","label","group"]].rename_axis("cell")
    kept.to_csv(dest/"cells.tsv",sep="\t")
    features.to_csv(dest/"genes.tsv",sep="\t",index=False)
    sparse.save_npz(dest/"matrix.npz",X,compressed=True)
    flow=meta.groupby(["patient","sample","source_filter","selected"],dropna=False).size().rename("cells").reset_index()
    flow.to_csv(raw/"sample_flow.tsv",sep="\t",index=False)
    meta[meta.selected].groupby(["label","group"]).size().rename("cells").to_csv(raw/"label_map.tsv",sep="\t")
    summary=dict(cohort=cohort,accession=ACC[cohort],decision=RATIONALE[cohort],
                 patients=int(cells.patient.nunique()),primary_specimens=int(cells["sample"].nunique()),genes=len(features),
                 input_annotated_cells=len(meta),excluded_annotated_cells=int((~meta.selected).sum()),retained_cells=len(cells),
                 nonzero_entries=int(X.nnz),retained_UMI=total,**extra,
                 groups={str(k):int(n) for k,n in cells.group.value_counts().items()},
                 artifacts={n:digest(dest/n) for n in ("cells.tsv","genes.tsv","matrix.npz")})
    (raw/"selection_and_QC.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
    print(cohort,summary["patients"],len(cells),len(features),total,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("cohorts",nargs="*",choices=list(ACC))
    args=p.parse_args();cohorts=args.cohorts or list(ACC)
    with ThreadPoolExecutor(len(cohorts)) as ex:list(ex.map(make,cohorts))

