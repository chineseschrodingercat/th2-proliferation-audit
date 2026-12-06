"""Attribute observed signature molecules to author-annotated cell populations."""
import io
import json
import re
import tarfile

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from definitions import DERIVED, NONIMMUNE, RAW, ROOT, GeneMap

OUT = ROOT/"Results/renal_cell_sources"
TYPES = {"Tumor":"Tumor","Tcell":"T_cells","Tcell_CD8":"T_cells","Macro":"Myeloid",
         "Macro_MKI67":"Myeloid","Mast":"Myeloid","vSMC":"Stroma_vascular","Peri":"Stroma_vascular",
         "Endo":"Stroma_vascular","Endo_PLVAP":"Stroma_vascular","Endo_ACKR1":"Stroma_vascular",
         "Plasma":"B_plasma","Bcell":"B_plasma","ua":"Unassigned"}
GROUPS = list(dict.fromkeys(TYPES.values())) + ["No_annotation"]


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    base = RAW/"GSE159115"
    md = pd.concat([pd.read_csv(base/f"GSE159115_{kind}_anno.csv.gz").assign(histology=kind)
                    for kind in ["ccRCC","chRCC","normal"]]).set_index("cell",verify_integrity=True)
    assert not md.cellfilt.any() and not md.doublet.any()
    panels = json.loads((DERIVED/"renal_panels.json").read_bytes())
    members = pd.read_csv(DERIVED/"source_membership.tsv",sep="\t",keep_default_na=False)
    families = members.loc[(members.source.eq("Bindea_S1") & ~members["set"].isin(NONIMMUNE)) |
                           members.source.eq("Charoentong_S6")]
    for (family,label), frame in families.groupby(["source","set"]):
        panels[f"{family}/{label}"] = sorted(set(frame.approved)-{""})
    assert len(panels)==57
    hgnc = pd.read_csv(RAW/"HGNC/hgnc_complete_set.txt",sep="\t",dtype=str).fillna("")
    hgnc = hgnc[hgnc.ensembl_gene_id.ne("") & hgnc.status.eq("Approved")]
    hgnc = hgnc[~hgnc.ensembl_gene_id.duplicated(keep=False)]
    ens = dict(zip(hgnc.ensembl_gene_id,hgnc.symbol))
    gm = GeneMap()
    scopes = set.union(*(set(s) for s in panels.values()))
    rng = np.random.default_rng(902026)
    patient_rows, gene_rows, details, flow, coverage, equal_n = [], [], [], [], [], []
    with tarfile.open(base/"GSE159115_RAW.tar","r:") as tar:
        for member in tar.getmembers():
            sample = re.search(r"_(SI_\d+)_",member.name)[1]
            annot = md[md["sample"].eq(sample)]
            assert annot.patient.nunique()==1 and annot.histology.nunique()==1
            patient, kind = annot[["patient","histology"]].iloc[0]
            with h5py.File(io.BytesIO(tar.extractfile(member).read())) as handle:
                h = handle["GRCh38"]
                X = sparse.csc_matrix((h["data"][:],h["indices"][:],h["indptr"][:]),shape=h["shape"][:])
                gene_ids = h["genes"].asstr()[:]
                names = h["gene_names"].asstr()[:]
                cells = pd.Index([sample+"_"+b for b in h["barcodes"].asstr()[:]])
            assert cells.is_unique and annot.index.isin(cells).all()
            depth = np.asarray(X.sum(axis=0)).ravel()
            hit = annot.reindex(cells)
            has = hit.patient.notna().to_numpy()
            assert np.array_equal(depth[has],hit.total_UMI.to_numpy()[has])
            flow.append((kind,patient,sample,len(cells),int(has.sum()),int((~has).sum()),int(depth[has].sum())))
            tags = hit.anno.fillna("No_annotation")
            for tag in sorted(tags.unique()):
                use = tags.eq(tag).to_numpy()
                details.append((kind,patient,sample,tag,int(use.sum()),int(depth[use].sum())))
            if kind=="normal":
                continue
            assert set(annot.anno)<=set(TYPES)
            grp = tags.map(dict(TYPES,No_annotation="No_annotation")).to_numpy()
            features = [ens[e] if e in ens else gm.resolve(n)[0] for e,n in zip(gene_ids,names)]
            targets = sorted(set(features) & scopes)
            gene_pos = {k:i for i,k in enumerate(targets)}
            src = [i for i,g in enumerate(features) if g in gene_pos]
            selector = sparse.csr_matrix((np.ones(len(src),dtype=int),([gene_pos[features[i]] for i in src],src)),
                                         shape=(len(targets),X.shape[0]))
            G = (selector @ X).tocsr()
            lookup = {k:[gene_pos[g] for g in v if g in gene_pos] for k,v in panels.items()}
            for k,ix in lookup.items():
                coverage.append((sample,k,len(panels[k]),len(ix),",".join(sorted(set(panels[k])-set(targets)))))
            assert all(len(lookup[k])==len(panels[k]) for k in ["Th2_full","Th2_candidate8","Th2_remaining"])
            coords = [(i,j) for i,idx in enumerate(lookup.values()) for j in idx]
            r,c = zip(*coords)
            lookup_matrix = sparse.csr_matrix((np.ones(len(r),dtype=int),(r,c)),shape=(len(panels),len(targets)))
            P = (lookup_matrix@G).toarray()
            norm = 10000*P / np.maximum(depth,1)[None,:]
            n_total = P.sum(axis=1)
            n_main = P[:,has].sum(axis=1)
            n_norm = norm[:,has].sum(axis=1)
            assert np.array_equal(P[0],P[1]+P[2])
            total_genes = np.asarray(G[:,has].sum(axis=1)).ravel()
            for group in GROUPS:
                mask = grp==group
                raw = P[:,mask].sum(axis=1)
                scaled = norm[:,mask].sum(axis=1)
                seen = (P[:,mask]>0).sum(axis=1)
                group_depth = int(depth[mask].sum())
                for i,key in enumerate(panels):
                    main_frac = raw[i]/n_main[i] if group!="No_annotation" and n_main[i] else np.nan
                    norm_frac = scaled[i]/n_norm[i] if group!="No_annotation" and n_norm[i] else np.nan
                    patient_rows.append((kind,patient,sample,key,group,int(mask.sum()),group_depth,int(seen[i]),
                       int(raw[i]),int(n_main[i]),int(n_total[i]),main_frac,
                       raw[i]/n_total[i] if n_total[i] else np.nan,norm_frac,
                       raw[i]*1e4/group_depth if group_depth else np.nan))
                graw = np.asarray(G[:,mask].sum(axis=1)).ravel()
                for gene in panels["Th2_full"]:
                    j = gene_pos[gene]
                    gene_rows.append((kind,patient,sample,group,gene,int(graw[j]),int(total_genes[j]),
                        graw[j]/total_genes[j] if total_genes[j] and group!="No_annotation" else np.nan))
            tumor = np.flatnonzero(grp=="Tumor")
            tcell = np.flatnonzero(grp=="T_cells")
            n = min(len(tumor),len(tcell))
            for i,key in enumerate(list(panels)[:3]):
                differences = []
                if n:
                    for _ in range(200):
                        left = rng.choice(tumor,n,replace=False)
                        right = rng.choice(tcell,n,replace=False)
                        differences.append(norm[i,left].mean()-norm[i,right].mean())
                quant = np.quantile(differences,[.025,.5,.975]) if differences else [np.nan]*3
                equal_n.append((kind,patient,key,len(tumor),len(tcell),n,len(differences),*quant))
    for fn,rows,cols in [
        ("sample_qc",flow,"histology patient sample raw_barcodes annotated omitted annotated_UMI"),
        ("author_labels",details,"histology patient sample original_label cells total_UMI"),
        ("panel_coverage",coverage,"sample panel mapped_genes measured missing"),
        ("genes",gene_rows,"histology patient sample group gene gene_UMI annotated_gene_UMI fraction"),
        ("equal_cell_sensitivity",equal_n,"histology patient panel tumor_cells T_cells matched_per_group draws q025 median q975")]:
        pd.DataFrame(rows,columns=cols.split()).to_csv(OUT/(fn+".tsv"),sep="\t",index=False)
    data = pd.DataFrame(patient_rows,columns=("histology patient sample panel group cells library_UMI "
        "detected_cells panel_UMI annotated_panel_UMI all_panel_UMI fraction all_barcodes_fraction "
        "depth_normalized_fraction per_10k_group_UMI").split())
    data.to_csv(OUT/"panel_sources.tsv",sep="\t",index=False)
    d = data[data.group.ne("No_annotation")]
    np.testing.assert_allclose(d.groupby(["patient","panel"]).fraction.sum(min_count=1).dropna(),1)
    assert d.patient.nunique()==8
    summary = d.groupby(["histology","panel","group"]).agg(patients=("fraction","count"),
        median=("fraction","median"),minimum=("fraction","min"),maximum=("fraction","max"),
        n_over_half=("fraction",lambda s:(s>.5).sum()),median_depth_normalized=("depth_normalized_fraction","median"),
        median_all_barcodes=("all_barcodes_fraction","median"))
    summary.to_csv(OUT/"patient_summary.tsv",sep="\t")
    print(summary.loc[("ccRCC","Th2_candidate8","Tumor")].to_string())


if __name__=="__main__":
    main()

