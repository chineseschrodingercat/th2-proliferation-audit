"""Render the seven main figures and Supplementary Figure 1 of the S09 manuscript.

Every plotted value is read from the frozen analysis outputs under Results/ and written,
panel by panel, to Manuscript/Source_Data. Figures are exported as editable SVG (text kept
as text, Arial) and 600 dpi PNG. Run from any directory:

    python3 render_main_figures.py            # all figures
    python3 render_main_figures.py 3 4        # selected figures; 0 = Supplementary Figure 1
"""

import argparse
import os
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
from matplotlib.transforms import blended_transform_factory
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "Results"
OUT = Path(os.environ.get("S09_OUT", ROOT / "Manuscript"))
QA = Path(os.environ.get("S09_QA", ROOT / "Results/_writing07_work/figure_qa"))

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 6.5, "axes.labelsize": 7, "axes.titlesize": 7, "axes.linewidth": .6,
    "xtick.labelsize": 6.3, "ytick.labelsize": 6.3, "legend.fontsize": 6.3,
    "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 2.4, "ytick.major.size": 2.4,
    "xtick.major.pad": 2, "ytick.major.pad": 2, "axes.labelpad": 2.5,
    "svg.fonttype": "none", "svg.hashsalt": "S09-commsbio", "pdf.fonttype": 42,
    "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black",
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "lines.solid_capstyle": "butt", "mathtext.default": "regular",
})


def sci(p, prefix="P = "):
    """P value as text with a mathtext power of ten."""
    if p >= 1e-3:
        return f"{prefix}{p:.3f}"
    mant, exp = f"{p:.1e}".split("e")
    return f"{prefix}{mant} × 10$^{{{int(exp)}}}$"

FULL, CYCLE, REST, PANT, E2F, TCELL, FULL_E2F = (
    "Th2_full", "Th2_candidate8", "Th2_remaining", "pan_T", "E2F_TARGETS", "T_cells", "Th2_full+E2F_TARGETS")
LABEL = {FULL: "Full (26)", CYCLE: "Cell cycle (8)", REST: "Remaining (18)", PANT: "Pan-T",
         E2F: "E2F", TCELL: "T-cell markers", FULL_E2F: "Full (26) + E2F"}
INK = {FULL: "#2F5D8A", CYCLE: "#C0502E", REST: "#3F8F80", PANT: "#8A9099", E2F: "#7D5BA6",
       TCELL: "#8A9099", FULL_E2F: "#222222"}
MARK = {FULL: "o", CYCLE: "^", REST: "s", PANT: "D", E2F: "D", TCELL: "D", FULL_E2F: "P"}
GREY, LIGHT, NULLC = "#7B8188", "#E6E8EA", "#9AA1A8"
TH2, PAN_TH2, PRO_B, BIND_T, CHAR_TH2 = ("Bindea_S1|Th2 cells", "PanImmune|Th2 cells",
                                         "xCell|pro B-cells%NOVERSHTERN%1.txt", "Bindea_S1|T cells",
                                         "Charoentong_S6|Type 2 T helper cell")
COHORTS = {"renal": "Renal", "breast": "Breast", "CRC": "CRC", "LUAD": "LUAD", "PDAC": "PDAC",
           "LIHC": "HCC", "HCC": "HCC", "HNSC": "HNSCC", "HNSCC": "HNSCC", "GBM": "GBM",
           "cSCC": "cSCC", "PRAD": "PRAD"}
P1 = "round06/P1/all10/"
CC8 = ["BIRC5", "CDC25C", "CDC7", "CENPF", "DHFR", "HELLS", "NEIL3", "WDHD1"]
WIDTH = 180.0
WRITES = {}


# ----------------------------------------------------------------------------- helpers

def read(path, **kw):
    return pd.read_csv(RESULTS / path, sep="\t", low_memory=False, **kw)


def record(key, name, data, *source):
    folder = OUT / "Source_Data" / key
    folder.mkdir(parents=True, exist_ok=True)
    data.to_csv(folder / f"{name}.tsv", sep="\t", index=False, lineterminator="\n")
    WRITES.setdefault(key, []).append({"table": f"{name}.tsv", "source": " | ".join(source), "rows": len(data)})


def new_fig(height):
    fig = plt.figure(figsize=(WIDTH / 25.4, height / 25.4))
    fig.height_mm = height
    return fig


def panel(fig, x, y, w, h, letter=None, title=None, lx=None):
    """Axes placed in millimetres from the top-left corner, with letter and title."""
    H = fig.height_mm
    ax = fig.add_axes([x / WIDTH, 1 - (y + h) / H, w / WIDTH, h / H])
    top = 1 - (y - 1.6) / H
    if letter:
        fig.text((lx if lx is not None else x - 10) / WIDTH, top, letter, fontsize=9,
                 fontweight="bold", va="bottom", ha="left")
    if title:
        fig.text(x / WIDTH, top, title, fontsize=7, fontweight="bold", va="bottom", ha="left")
    return ax


def zero(ax, value=0, vertical=False, **kw):
    style = dict(color=GREY, lw=.6, ls=(0, (2, 2)), zorder=0)
    style.update(kw)
    (ax.axvline if vertical else ax.axhline)(value, **style)


def ci(ax, x, y, lo, hi, color, marker="o", size=3.6, horizontal=True, open_=False, lw=.85, z=3):
    kw = dict(fmt=marker, color=color, ms=size, capsize=1.6, capthick=.7, lw=lw, zorder=z,
              mfc="white" if open_ else color, mec=color, mew=.8)
    if horizontal:
        ax.errorbar(x, y, xerr=[[x - lo], [hi - x]], **kw)
    else:
        ax.errorbar(x, y, yerr=[[y - lo], [hi - y]], **kw)


def hazard_axis(ax, limits, ticks, label="Hazard ratio per SD"):
    ax.set_xscale("log")
    ax.set_xlim(limits)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_locator(NullLocator())
    zero(ax, 1, vertical=True)
    ax.set_xlabel(label)


def key_handles(keys, size=3.6, open_keys=()):
    return [Line2D([], [], marker=MARK[k], color=INK[k], lw=0, ms=size,
                   mfc="white" if k in open_keys else INK[k], label=LABEL[k]) for k in keys]


def spread(n, width=.40):
    return ((np.arange(n) * .61803398875 + .5) % 1 - .5) * width


def no_yaxis(ax):
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def export(fig, stem, key):
    (OUT / "Figures").mkdir(parents=True, exist_ok=True)
    QA.mkdir(parents=True, exist_ok=True)
    meta = {"Title": stem.replace("_", " ")}
    fig.savefig(OUT / "Figures" / f"{stem}.svg", metadata={**meta, "Date": None})
    fig.savefig(OUT / "Figures" / f"{stem}.png", dpi=600, facecolor="white", metadata=meta)
    fig.savefig(QA / f"{stem}_preview.png", dpi=170, facecolor="white")
    pd.DataFrame(WRITES[key]).to_csv(OUT / "Source_Data" / key / "table_index.tsv", sep="\t", index=False)
    plt.close(fig)


# ----------------------------------------------------------------------------- Figure 1

def figure_1():
    key = "Figure_1"
    fig = new_fig(110)
    pp = "Data/derived/definitions/th2_provenance.tsv"
    prov = pd.read_csv(ROOT / pp, sep="\t")
    lists = ["Bindea_S1", "Senbabaoglu_S1", "Ricketts_S4", "PanImmune"]
    prov = prov.loc[prov.source.isin(lists)].copy()
    sets = prov.groupby("source").approved.apply(lambda s: set(s.dropna()))
    assert all(len(sets[s]) == 26 for s in lists)
    assert len(set.intersection(*[sets[s] for s in lists])) == 26
    record(key, "a_signature_provenance", prov, pp)
    genes = sorted(sets["Bindea_S1"])
    assert set(CC8) <= set(genes)
    rest = [g for g in genes if g not in CC8]
    record(key, "b_gene_membership", pd.DataFrame({"gene": genes, "component": [
        "cell_cycle_8" if g in CC8 else "remaining_18" for g in genes]}), pp)

    # a, provenance and reuse of the list
    ax = panel(fig, 9, 8, 101, 38, "a", "One 26-gene list, reused across cancers", lx=1)
    ax.set_axis_off()
    ax.set_xlim(0, 101)
    ax.set_ylim(0, 38)
    boxes = [("Bindea 2013", "Colorectal cancer\nimmune landscape\nTh2 list compiled"),
             ("Şenbabaoğlu 2016", "Clear cell RCC\nTh2 linked to\nadverse outcome"),
             ("Ricketts 2018", "TCGA renal cancer\nadverse in every\nhistology"),
             ("Thorsson 2018", "PanImmune\ncatalogue\n33 cancer types")]
    for i, (head, body) in enumerate(boxes):
        x0 = 1 + i * 25.6
        ax.add_patch(FancyBboxPatch((x0, 13), 22.4, 22, boxstyle="round,pad=0,rounding_size=1.6",
                                    fc="#EAF0F6" if i == 0 else "#F3F4F5", ec="#59636D", lw=.6))
        ax.text(x0 + 11.2, 31.4, head, ha="center", va="center", fontsize=6.2, fontweight="bold")
        ax.text(x0 + 11.2, 21.8, body, ha="center", va="center", fontsize=5.9, linespacing=1.3)
        if i:
            ax.add_patch(FancyArrowPatch((x0 - 3.1, 24), (x0 - .2, 24), arrowstyle="-|>",
                                         mutation_scale=8, color="#3E4852", lw=.9, shrinkA=0, shrinkB=0))
    ax.plot([1, 1, 100.6, 100.6], [10.6, 9, 9, 10.6], color="#59636D", lw=.6)
    ax.text(50.8, 4.6, "Same 26 mapped genes in all four published lists", ha="center", va="center",
            fontsize=6.3, color="#3E4852")

    # b, membership
    ax = panel(fig, 122, 8, 56, 38, "b", "Members of the Th2 list", lx=115)
    ax.set_axis_off()
    ax.set_xlim(0, 56)
    ax.set_ylim(0, 38)
    def tiles(names, top, color, fill):
        for i, g in enumerate(names):
            r, c = divmod(i, 5)
            x0, y0 = c * 11.2, top - (r + 1) * 4.7
            ax.add_patch(FancyBboxPatch((x0 + .25, y0 + .35), 10.5, 3.9,
                                        boxstyle="round,pad=0,rounding_size=.8", fc=fill, ec="none"))
            ax.text(x0 + 5.5, y0 + 2.3, g, ha="center", va="center", fontsize=5.5, style="italic",
                    color=color)
    ax.text(0, 36.6, "Cell-cycle component (8)", fontsize=6.3, fontweight="bold", color=INK[CYCLE], va="center")
    tiles(CC8, 34.6, "#7A2A15", "#F4DDD4")
    ax.text(0, 23.6, "Remaining genes (18)", fontsize=6.3, fontweight="bold", color=INK[REST], va="center")
    tiles(rest, 21.6, "#1F4E46", "#DCEDE9")

    # c,d, E2F correlations
    tc = "round04/T1/paircorr.tsv"
    tcga = read(tc).query("method == 'ssGSEA' and other == @E2F and panel in [@FULL, @CYCLE, @REST]")
    assert tcga.cancer.nunique() == 33
    record(key, "c_tcga_e2f_correlations", tcga, f"Results/{tc}")
    dp = "round04/T4/DepMap_lineage.tsv"
    dep = read(dp).query("method == 'ssGSEA' and panel in [@FULL, @CYCLE, @REST] and lineage != 'all_unadjusted'")
    assert dep.lineage.nunique() == 27
    dep = dep.query("n >= 5")
    assert dep.lineage.nunique() == 23
    record(key, "d_depmap_e2f_correlations", dep, f"Results/{dp}")
    for letter, data, unit, value, x, title in [
            ("c", tcga, "cancer", "rho", 15, "Tumours: 33 TCGA cancer types"),
            ("d", dep, "lineage", "rho_E2F", 106, "Cancer cell lines: 23 DepMap lineages")]:
        ax = panel(fig, x, 58, 66, 40, letter, title, lx=x - 13)
        zero(ax)
        units = sorted(data[unit].unique())
        off = dict(zip(units, spread(len(units), .44)))
        wide = data.pivot(index=unit, columns="panel", values=value)[[FULL, CYCLE, REST]]
        for u, row in wide.iterrows():
            ax.plot(np.arange(3) + off[u], row.values, color="#C9CDD1", lw=.35, zorder=1)
        for i, p in enumerate([FULL, CYCLE, REST]):
            v = wide[p]
            ax.scatter(i + np.array([off[u] for u in v.index]), v.values, s=9, marker=MARK[p],
                       color=INK[p], alpha=.8, lw=0, zorder=2)
            ax.hlines(np.median(v), i - .3, i + .3, color="black", lw=1.1, zorder=3)
            ax.text(i, 1.07, f"{np.median(v):.2f}".replace("-", "−"), ha="center", va="bottom", fontsize=6)
        ax.text(-.52, 1.07, "Median", ha="left", va="bottom", fontsize=5.6, color=GREY)
        ax.set_xticks(range(3), ["Full\n(26 genes)", "Cell cycle\n(8 genes)", "Remaining\n(18 genes)"])
        ax.set(xlim=(-.55, 2.55), ylim=(-.76, 1.19), yticks=[-.5, 0, .5, 1])
        assert data[value].between(-.76, 1.19).all()
        ax.set_ylabel("Correlation with E2F score (ρ)")
        ax.tick_params(axis="x", length=0, pad=3)
    export(fig, "Figure_1", key)


# ----------------------------------------------------------------------------- Figure 2

def figure_2():
    key = "Figure_2"
    fig = new_fig(134)
    path = P1 + "patient_sources.tsv.gz"
    d = read(path).query("scenario == 'native' and signature == @TH2")
    groups = list(d.cohort.drop_duplicates())
    d = pd.concat([d.loc[d.cohort.eq(c)].sort_values("target", ascending=False) for c in groups], ignore_index=True)
    assert len(d) == 202
    d["outside_T_NK"] = 1 - d.target
    med = d.groupby("cohort", sort=False).outside_T_NK.median()
    assert abs(np.median(med) - .882) < .001
    record(key, "a_captured_signature_UMIs", d, f"Results/{path}")
    record(key, "a_cohort_median_outside_T_NK", med.rename("median_outside_T_NK").reset_index(), f"Results/{path}")
    exact_path = "round04/T4/Th2_nonT_by_patient.tsv"
    exact = read(exact_path).query("signature == @FULL")
    record(key, "a_T_cell_only_attribution_four_cohorts", exact, f"Results/{exact_path}")

    ax = panel(fig, 16, 17, 161, 38)
    fig.text(16 / WIDTH, 1 - 2.4 / fig.height_mm, "Cellular sources of captured Th2-signature RNA in 202 tumours",
             fontsize=7, fontweight="bold", va="top")
    fig.text(1 / WIDTH, 1 - 2.0 / fig.height_mm, "a", fontsize=9, fontweight="bold", va="top")
    keys = ["target", "malignant", "other_immune", "stroma", "other"]
    colors = ["#6F5B9A", "#2A7187", "#D9AE62", "#93B6A2", "#D7DADC"]
    names = ["T/NK cells", "Malignant cells", "Other immune", "Stromal/vascular", "Other/unassigned"]
    base = np.zeros(len(d))
    for k, c, n in zip(keys, colors, names):
        ax.bar(np.arange(len(d)), d[k] * 100, bottom=base, width=1, color=c, lw=0, label=n)
        base += d[k].to_numpy() * 100
    ticks, labels = [], []
    for c in groups:
        pos = np.flatnonzero(d.cohort.eq(c))
        mid = (pos.min() + pos.max()) / 2
        ticks.append(mid)
        labels.append(f"{COHORTS.get(c, c)}\n{len(pos)}")
        if pos.min():
            ax.axvline(pos.min() - .5, color="white", lw=.8)
        ax.text(mid, 103.8, f"{100 * med[c]:.0f}%", ha="center", va="bottom", fontsize=5.35)
    ax.text(-.016, 103.8, "Outside T/NK", transform=blended_transform_factory(ax.transAxes, ax.transData),
            ha="right", va="bottom", fontsize=5.4, fontweight="bold")
    ax.set(xlim=(-.5, len(d) - .5), ylim=(0, 100), yticks=[0, 50, 100])
    ax.set_ylabel("Signature UMIs (%)")
    ax.set_xticks(ticks, labels, fontsize=6)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.spines["bottom"].set_visible(False)
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.10), ncol=5, fontsize=6.1, handlelength=1,
              handleheight=.8, columnspacing=1.1, borderaxespad=0)

    # b, per-cell expression and share in ccRCC
    ep = "renal_cell_sources/equal_cell_sensitivity.tsv"
    m = read(ep).query("histology == 'ccRCC' and panel in [@FULL, @CYCLE]").copy()
    m["T_minus_tumour_median"] = -m["median"]
    m["T_minus_tumour_q025"] = -m.q975
    m["T_minus_tumour_q975"] = -m.q025
    share = exact.loc[exact.cohort.eq("renal"), ["patient", "T_fraction"]]
    m = m.merge(share, on="patient", validate="many_to_one")
    pts = list(m.patient.drop_duplicates())
    assert len(pts) == 7 and abs(share.set_index("patient").loc[pts, "T_fraction"].median() - .0215) < .0005
    record(key, "b_per_cell_expression_ccRCC", m, f"Results/{ep}", f"Results/{exact_path}")
    ax = panel(fig, 17, 74, 33, 36, "b", "Per-cell level vs RNA share", lx=1)
    zero(ax, vertical=True)
    for off, p in zip([-.16, .16], [FULL, CYCLE]):
        for r in m.loc[m.panel.eq(p)].itertuples():
            ci(ax, r.T_minus_tumour_median, pts.index(r.patient) + off, r.T_minus_tumour_q025,
               r.T_minus_tumour_q975, INK[p], MARK[p], size=3)
    ax.set_yticks(range(len(pts)), [f"ccRCC {i + 1}" for i in range(len(pts))], fontsize=6)
    ax.set_ylim(len(pts) - .45, -1.45)
    ax.set_xlim(-.6, 9.6)
    ax.set_xticks([0, 4, 8])
    ax.set_xlabel("T cell − tumour cell\n(signature UMIs per 10$^{4}$)")
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    ax.text(1.05, -.95, "T-cell share", transform=tr, fontsize=5.8, fontweight="bold", va="center", ha="left")
    for i, ppt in enumerate(pts):
        f = share.set_index("patient").loc[ppt, "T_fraction"]
        ax.text(1.05, i, f"{100 * f:.1f}%", transform=tr, fontsize=6, va="center", ha="left")
    ax.legend(handles=key_handles([FULL, CYCLE], 3), loc="upper center", bbox_to_anchor=(.62, -.36),
              ncol=2, handletextpad=.2, columnspacing=.8)

    # c, ten-cohort tracking
    tp, pp_ = P1 + "tracking.tsv", P1 + "pooled_tracking.tsv"
    sigs = [(TH2, "Th2 (26)", INK[FULL]), (BIND_T, "Pan-T", "#6B7178")]
    refs = [("target", "T/NK\nfraction"), ("malignant_E2F", "Malignant\nE2F")]
    tr_ = read(tp).query("scenario == 'native' and signature in [@TH2, @BIND_T] and reference in ['target', 'malignant_E2F']")
    po = read(pp_).query("scenario == 'native' and signature in [@TH2, @BIND_T] and reference in ['target', 'malignant_E2F']")
    th2_pool = po.set_index(["signature", "reference"]).rho
    assert abs(th2_pool[(TH2, "malignant_E2F")] - .431) < .001 and abs(th2_pool[(TH2, "target")] - .282) < .001
    record(key, "c_cohort_tracking", tr_, f"Results/{tp}")
    record(key, "c_pooled_tracking", po, f"Results/{pp_}")
    ax = panel(fig, 76, 74, 42, 36, "c", "Patient-level tracking, 10 cohorts", lx=63)
    zero(ax)
    xpos = 0
    ticks, labels = [], []
    for s, sname, color in sigs:
        for ref, rname in refs:
            q = tr_.loc[tr_.signature.eq(s) & tr_.reference.eq(ref)]
            ax.scatter(xpos + spread(len(q), .34), q.rho, s=7, color=color, alpha=.45, lw=0, zorder=2)
            r = po.loc[po.signature.eq(s) & po.reference.eq(ref)].iloc[0]
            ci(ax, xpos, r.rho, r.lo, r.hi, color, "o", size=4, horizontal=False, lw=1.1)
            ticks.append(xpos)
            labels.append(rname)
            xpos += 1
        xpos += .45
    ax.set_xticks(ticks, labels, fontsize=5.9)
    ax.tick_params(axis="x", length=0)
    ax.set(ylim=(-1.05, 1.08), xlim=(-.55, xpos - .9), yticks=[-1, -.5, 0, .5, 1])
    ax.set_ylabel("Spearman ρ with reference")
    group_labels(ax, sigs)

    # d, matched breast bulk and pseudobulk
    wp = "round05/P1/Wu_matched24.tsv"
    w = read(wp)
    w = w.loc[w.signature.isin([TH2, BIND_T]) & w.reference.isin(["target", "malignant_E2F"])]
    record(key, "d_matched_breast_bulk", w, f"Results/{wp}")
    ax = panel(fig, 136, 74, 41, 36, "d", "Same 24 breast tumours", lx=124)
    zero(ax)
    xpos = 0
    ticks, labels = [], []
    for s, sname, color in sigs:
        for ref, rname in refs:
            q = w.loc[w.signature.eq(s) & w.reference.eq(ref)].set_index("assay")
            y = q.loc[["paired_pseudobulk", "real_bulk"], "rho"].to_numpy()
            xx = np.array([xpos - .17, xpos + .17])
            ax.plot(xx, y, color="#A9B0B6", lw=.7, zorder=1)
            ax.scatter(xx[0], y[0], s=18, facecolor="white", edgecolor=color, lw=.9, zorder=3)
            ax.scatter(xx[1], y[1], s=18, color=color, lw=0, zorder=3)
            ticks.append(xpos)
            labels.append(rname)
            xpos += 1
        xpos += .45
    ax.set_xticks(ticks, labels, fontsize=5.9)
    ax.tick_params(axis="x", length=0)
    ax.set(ylim=(-.2, 1.0), xlim=(-.55, xpos - .9), yticks=[0, .5, 1])
    ax.set_ylabel("Spearman ρ")
    ax.legend(handles=[Line2D([], [], marker="o", lw=0, ms=3.6, mfc="white", mec="#555", label="Pseudobulk"),
                       Line2D([], [], marker="o", lw=0, ms=3.6, color="#555", label="Bulk RNA-seq")],
              loc="upper center", bbox_to_anchor=(.5, -.36), ncol=2, handletextpad=.2, columnspacing=.8)
    group_labels(ax, sigs)
    export(fig, "Figure_2", key)


def group_labels(ax, sigs):
    """Signature names under the paired reference tick labels."""
    tr = blended_transform_factory(ax.transData, ax.transAxes)
    for x0, (_, name, color) in zip([0, 2.45], sigs):
        ax.plot([x0 - .3, x0 + 1.3], [-.255, -.255], transform=tr, color=color, lw=.7, clip_on=False)
        ax.text(x0 + .5, -.27, name, transform=tr, ha="center", va="top", fontsize=6.2, color=color,
                fontweight="bold")


# ----------------------------------------------------------------------------- Figure 3

def figure_3():
    key = "Figure_3"
    fig = new_fig(129)
    scores = [FULL, CYCLE, REST, E2F]
    cp, tp, gp = "cdk46/contrasts.tsv", "cdk46/external_T47D.tsv", "round04/T5/GSE145316_effects.tsv"
    c = read(cp).query("method == 'ssGSEA' and panel in @scores")
    t47 = read(tp).query("panel in @scores").assign(study="GSE297939", genotype="Parent")
    g = read(gp).query("method == 'ssGSEA' and panel in @scores").assign(study="GSE145316")
    rows = [("GSE99060", "MCF7, abemaciclib\n0.25 μM, 7 d"), ("GSE307843", "MCF7, abemaciclib\n0.5 μM, 5 d"),
            ("GSE297939", "T-47D, palbociclib\n1 μM, 24 h"), ("GSE145316", "MCF7, palbociclib\n0.25 μM, 48 h")]
    a = pd.concat([
        c.query("study == 'GSE99060' and primary == True"),
        c.query("study == 'GSE307843' and genotype == 'Parent'"),
        t47,
        g.query("genotype == 'wild type'")], ignore_index=True)
    a["study"] = a["study"].fillna("GSE145316")
    assert len(a) == 16
    a["eligible_full_coverage"] = a.get("eligible", True)
    a.loc[a.study.ne("GSE297939"), "eligible_full_coverage"] = True
    cols = ["study", "panel", "delta", "raw_low95", "raw_high95", "d", "d_low95", "d_high95", "eligible_full_coverage"]
    record(key, "a_drug_effects", a[cols], f"Results/{cp}", f"Results/{tp}", f"Results/{gp}")
    ratio = a.pivot(index="study", columns="panel", values="d")
    ratio = (ratio[FULL] / ratio[E2F]).abs().rename("full_to_E2F_standardized_ratio").reset_index()
    assert ratio.full_to_E2F_standardized_ratio.lt(.5).all()
    record(key, "a_prespecified_U3_ratio", ratio, f"Results/{cp}", f"Results/{tp}", f"Results/{gp}")

    ax = panel(fig, 37, 9, 55, 50, "a", "Drug response in breast cancer cells", lx=1)
    zero(ax, vertical=True)
    offs = dict(zip(scores, [-.27, -.09, .09, .27]))
    for i, (study, _) in enumerate(rows):
        for p in scores:
            r = a.loc[a.study.eq(study) & a.panel.eq(p)].iloc[0]
            ci(ax, r.delta / 1e3, i + offs[p], r.raw_low95 / 1e3, r.raw_high95 / 1e3, INK[p], MARK[p],
               size=3.1, open_=not bool(r.eligible_full_coverage))
            if not bool(r.eligible_full_coverage):
                ax.text(r.delta / 1e3 + .28, i + offs[p] + .02, "<80% cov.", fontsize=5.2,
                        color=INK[p], va="center", ha="left")
    ax.set_yticks(range(4), [lab for _, lab in rows], fontsize=6)
    ax.set_ylim(3.5, -.5)
    ax.set_xlim(-9.6, 2.2)
    ax.set_xticks([-8, -6, -4, -2, 0, 2])
    ax.set_xlabel("Drug − vehicle score (×10³)")
    ax.legend(handles=key_handles(scores, 3.2), loc="upper center", bbox_to_anchor=(.40, -.21), ncol=4,
              handletextpad=.15, columnspacing=.7)

    # b, isogenic RB1
    rb1 = read("cdk46/RB1_interaction.tsv").query("method == 'ssGSEA'")
    rb2 = read("round04/T5/GSE145316_interactions.tsv").query("method == 'ssGSEA'")
    blocks = [("GSE307843", "MCF7 + abemaciclib", c.query("study == 'GSE307843'"), "Parent", "RB1 knockout",
               rb1.set_index("panel").p),
              ("GSE145316", "MCF7 + palbociclib", g, "wild type", "RB Knockout", rb2.set_index("panel").p_interaction)]
    btab = []
    ax = panel(fig, 122, 9, 55, 50, "b", "Response requires RB1", lx=100)
    zero(ax, vertical=True)
    y, yt, yl = 0, [], []
    for study, name, df, wt, ko, pint in blocks:
        ax.text(-9.5, y - 1.15, name, fontsize=6.1, fontweight="bold", va="center", ha="left")
        ax.text(-9.5, y - .58, sci(pint[CYCLE], "Cell-cycle interaction P = "), fontsize=5.6, va="center",
                ha="left", color=INK[CYCLE])
        for p in scores:
            rw = df.loc[df.panel.eq(p) & df.genotype.eq(wt)].iloc[0]
            rk = df.loc[df.panel.eq(p) & df.genotype.eq(ko)].iloc[0]
            ax.plot([rw.delta / 1e3, rk.delta / 1e3], [y, y], color="#B5BBC0", lw=.7, zorder=1)
            ci(ax, rw.delta / 1e3, y, rw.raw_low95 / 1e3, rw.raw_high95 / 1e3, INK[p], MARK[p], 3.1)
            ci(ax, rk.delta / 1e3, y, rk.raw_low95 / 1e3, rk.raw_high95 / 1e3, INK[p], MARK[p], 3.1, open_=True)
            btab.append({"study": study, "panel": p, "parental_delta": rw.delta, "parental_lo": rw.raw_low95,
                         "parental_hi": rw.raw_high95, "RB1_KO_delta": rk.delta, "RB1_KO_lo": rk.raw_low95,
                         "RB1_KO_hi": rk.raw_high95, "interaction_P": pint[p]})
            yt.append(y)
            yl.append(LABEL[p])
            y += 1
        y += 1.6
    record(key, "b_RB1_isogenic_effects", pd.DataFrame(btab), "Results/cdk46/contrasts.tsv",
           "Results/round04/T5/GSE145316_effects.tsv", "Results/cdk46/RB1_interaction.tsv",
           "Results/round04/T5/GSE145316_interactions.tsv")
    ax.set_yticks(yt, yl, fontsize=6)
    ax.set_ylim(y - 1.2, -1.6)
    ax.set_xlim(-9.6, 2.8)
    ax.set_xticks([-8, -6, -4, -2, 0, 2])
    ax.set_xlabel("Drug − vehicle score (×10³)")
    ax.legend(handles=[Line2D([], [], marker="o", lw=0, ms=3.4, color="#555", label="Parental/wild type"),
                       Line2D([], [], marker="o", lw=0, ms=3.4, mfc="white", mec="#555", label="RB1 knockout")],
              loc="upper center", bbox_to_anchor=(.42, -.2), ncol=2, handletextpad=.2, columnspacing=.8)

    # c, NeoPalAna pairs
    npth, nr = "round04/T5/Neo_pairs.tsv", "round04/T5/Neo_results.tsv"
    pairs = read(npth).query("method == 'ssGSEA' and eligible == True")
    n = read(nr).query("method == 'ssGSEA' and analysis == 'strict'")
    record(key, "c_neopalana_paired_changes", pairs, f"Results/{npth}")
    record(key, "cd_neopalana_summary", n, f"Results/{nr}")
    neo = [FULL, CYCLE, E2F, TCELL]
    ax = panel(fig, 15, 84, 72, 34, "c", "NeoPalAna: day 15 vs day 1 biopsies", lx=1)
    zero(ax)
    for i, p in enumerate(neo):
        v = pairs.loc[pairs.panel.eq(p), "delta"] / 1e3
        ax.scatter(i + spread(len(v), .4), v, s=9, marker=MARK[p], color=INK[p], alpha=.55, lw=0, zorder=2)
        s = n.loc[n.panel.eq(p)].iloc[0]
        ci(ax, i + .34, s.change / 1e3, s.lo / 1e3, s.hi / 1e3, "black", "o", 2.8, horizontal=False)
    ax.set_xticks(range(4), [f"{LABEL[p]}\nn = {int(n.loc[n.panel.eq(p), 'n'].iloc[0])}" for p in neo], fontsize=6)
    ax.tick_params(axis="x", length=0)
    ax.set(xlim=(-.55, 3.7), ylim=(-10.5, 10.5))
    ax.set_ylabel("Paired change (×10³)")

    ax = panel(fig, 122, 84, 55, 34, "d", "Standardized paired change", lx=100)
    ax.axvspan(-.5, .5, color="#E4EFEA", zorder=0, lw=0)
    zero(ax, vertical=True)
    for i, p in enumerate(neo):
        s = n.loc[n.panel.eq(p)].iloc[0]
        ci(ax, s.dz, i, s.dz_lo90, s.dz_hi90, INK[p], MARK[p], 3.4)
    ax.set_yticks(range(4), [LABEL[p] for p in neo], fontsize=6)
    ax.set_xlim(-1.75, 1.0)
    ax.set_xlabel("Standardized paired change, $d_z$ (90% CI)")
    ax.text(0, -.36, "Equivalence\nmargin", ha="center", va="bottom", fontsize=5.3,
            color="#3E6B5A", linespacing=1.05)
    ax.set_ylim(3.55, -1.05)
    export(fig, "Figure_3", key)


# ----------------------------------------------------------------------------- Figure 4

def km_panel(fig, x, y, name, key, km, counts, risk_years=(0, 5, 10, 15), letter=None, lx=None, first=False):
    q = counts.loc[counts.group.eq(key)].iloc[0]
    ax = panel(fig, x, y, 34, 25, letter, f"{name} (n = {q.n})", lx=lx)
    for high, color, ls in [(False, INK[FULL], "-"), (True, INK[CYCLE], "-")]:
        sub = km.loc[km.group.eq(key) & km.high.eq(high)].sort_values("time")
        yrs = sub.time / 365.25
        ax.step(yrs, 100 * sub.survival, where="post", color=color, lw=.9, ls=ls)
        cen = sub.censors.gt(0)
        ax.plot(yrs[cen], 100 * sub.survival[cen], "|", color=color, ms=2, mew=.4)
        risk = [int(sub.loc[sub.time >= yy * 365.25, "risk"].iloc[0]) if (sub.time >= yy * 365.25).any() else 0
                for yy in risk_years]
        row = 1 if high else 0
        for yy, rr in zip(risk_years, risk):
            ax.text(yy, -48 - 10 * row, str(rr), ha="center", va="center", fontsize=5.6, color=color, clip_on=False)
    if first:
        ax.text(-2.2, -48, "Low", ha="right", va="center", fontsize=5.6, color=INK[FULL], clip_on=False)
        ax.text(-2.2, -58, "High", ha="right", va="center", fontsize=5.6, color=INK[CYCLE], clip_on=False)
        ax.text(-2.2, -37, "At risk", ha="right", va="center", fontsize=5.6, fontweight="bold", clip_on=False)
    p = q.p
    ax.text(.97, .05, sci(p, "Log-rank P = "), transform=ax.transAxes, ha="right", va="bottom", fontsize=5.6)
    ax.set(xlim=(0, 16), ylim=(0, 104), xticks=list(risk_years), yticks=[0, 50, 100])
    ax.set_xlabel("Years", labelpad=1)
    if first:
        ax.set_ylabel("Overall survival (%)")
    return ax


def figure_4():
    key = "Figure_4"
    fig = new_fig(178)
    kp, cnt = "renal_followup/figure6C_km.tsv", "renal_followup/figure6C_counts.tsv"
    km = read(kp)
    counts = read(cnt).query("score == @FULL and include_zero == False")
    groups = [("ccRCC", "Clear cell"), ("PRCC", "Papillary"), ("ChRCC", "Chromophobe"), ("Type2_histology", "Papillary type 2")]
    record(key, "ad_ricketts_km", km.loc[km.group.isin([g for g, _ in groups])], f"Results/{kp}")
    record(key, "ad_ricketts_group_counts_logrank", counts, f"Results/{cnt}")
    for j, (g, name) in enumerate(groups):
        km_panel(fig, 14 + j * 44, 9, name, g, km, counts, letter="abcd"[j], lx=1 + j * 44 if j == 0 else 4 + j * 44,
                 first=j == 0)
    fig.legend(handles=[Line2D([], [], color=INK[FULL], lw=1.2, label="Full score at or below histology median"),
                        Line2D([], [], color=INK[CYCLE], lw=1.2, label="Full score above histology median")],
               loc="upper center", bbox_to_anchor=(.5, 1 - 57 / fig.height_mm), ncol=2, handlelength=1.6,
               columnspacing=2)

    # e, continuous HRs by histology
    cx = "renal_followup/figure6C_cox.tsv"
    cox = read(cx).query("group in ['ccRCC', 'PRCC', 'ChRCC', 'Type2_histology']")
    record(key, "e_ricketts_continuous_cox", cox, f"Results/{cx}")
    hist = [("ccRCC", "Clear cell"), ("PRCC", "Papillary"), ("ChRCC", "Chromophobe"),
            ("Type2_histology", "Papillary type 2")]
    ax = panel(fig, 20, 70, 31, 34, "e", "Continuous score", lx=1)
    for i, (g, name) in enumerate(hist):
        for off, p in zip([-.24, 0, .24], [FULL, CYCLE, REST]):
            r = cox.loc[cox.group.eq(g) & cox.score.eq(p)].iloc[0]
            ci(ax, r.HR, i + off, r.lower, r.upper, INK[p], MARK[p], 3)
    ax.set_yticks(range(4), [nm for _, nm in hist], fontsize=6)
    ax.set_ylim(3.5, -.5)
    hazard_axis(ax, (.85, 11), [1, 2, 5, 10])
    ax.legend(handles=key_handles([FULL, CYCLE, REST], 3), loc="upper center", bbox_to_anchor=(.45, -.27),
              ncol=1, handletextpad=.2, labelspacing=.25)

    # f, targeted versus random deletion
    nc = "renal_followup/figure6C_contrast.tsv"
    dl = read(nc).query("metric == 'deletion_delta' and group in ['ccRCC', 'PRCC', 'ChRCC', 'Type2_histology']")
    record(key, "f_targeted_vs_random_deletion", dl, f"Results/{nc}")
    ax = panel(fig, 73, 70, 36, 34, "f", "Delete 8 vs 8 random genes", lx=54)
    zero(ax, vertical=True)
    for i, (g, name) in enumerate(hist):
        r = dl.loc[dl.group.eq(g)].iloc[0]
        ax.plot([r.null_q025, r.null_q975], [i, i], color=NULLC, lw=3.2, solid_capstyle="butt", zorder=1, alpha=.55)
        ax.plot(r.null_median, i, "|", color="#5E666D", ms=6, mew=1, zorder=2)
        ax.plot(r.observed, i, "D", color=INK[CYCLE], ms=3.6, zorder=3)
        ax.text(1.20, i, f"P = {r.p_empirical:.3f}", fontsize=5.6, va="center", ha="right", color="#333")
    ax.set_yticks(range(4), [nm for _, nm in hist], fontsize=6)
    ax.set_ylim(3.5, -.5)
    ax.set_xlim(-.35, 1.22)
    ax.set_xticks([0, .25, .5, .75])
    ax.set_xlabel("Decrease in log HR")
    ax.legend(handles=[Line2D([], [], color=NULLC, lw=3.2, alpha=.55, label="Random 95% range"),
                       Line2D([], [], marker="D", lw=0, color=INK[CYCLE], ms=3.4, label="Cell-cycle 8 removed")],
              loc="upper center", bbox_to_anchor=(.5, -.27), ncol=1, handletextpad=.4, labelspacing=.25)

    # g, remaining score versus matched random 18-gene sets
    mp = "round04/T2/matched18.tsv"
    mt = read(mp)
    order = [("ccRCC", "unadjusted", "Clear cell"), ("PRCC", "unadjusted", "Papillary"),
             ("PRCC", "subtype", "Papillary\n(subtype-adj.)"), ("ChRCC", "unadjusted", "Chromophobe"),
             ("Type2_nonCIMP", "unadjusted", "Type 2\n(non-CIMP)")]
    record(key, "g_remaining_vs_matched_random18", mt, f"Results/{mp}")
    ax = panel(fig, 138, 70, 39, 34, "g", "Remaining 18 vs matched sets", lx=117)
    zero(ax, vertical=True)
    for i, (g, model, name) in enumerate(order):
        r = mt.loc[mt.group.eq(g) & mt.model.eq(model)].iloc[0]
        ax.plot([r.lo, r.hi], [i, i], color=NULLC, lw=3.2, zorder=1, alpha=.55)
        ax.plot(r["median"], i, "|", color="#5E666D", ms=6, mew=1, zorder=2)
        ax.plot(r.obs, i, MARK[REST], color=INK[REST], ms=3.6, zorder=3)
        ax.text(1.73, i, f"P = {r.upper_p:.3f}", fontsize=5.6, va="center", ha="right", color="#333")
    ax.set_yticks(range(5), [nm for _, _, nm in order], fontsize=5.8)
    ax.set_ylim(4.55, -.55)
    ax.set_xlim(-.7, 1.76)
    ax.set_xticks([-.5, 0, .5, 1])
    ax.set_xlabel("Remaining-score log HR")
    ax.legend(handles=[Line2D([], [], color=NULLC, lw=3.2, alpha=.55, label="Matched random 95%"),
                       Line2D([], [], marker="s", lw=0, color=INK[REST], ms=3.4, label="Observed")],
              loc="upper center", bbox_to_anchor=(.38, -.27), ncol=1, handletextpad=.4, labelspacing=.25)

    # h, other cohorts
    sel = [FULL, REST, FULL_E2F]
    rp, sp = "round05/renal_endpoints.tsv", "three_cohorts/Sen2016/survival.tsv"
    sc, ip = "three_cohorts/SCANB/OS_models.tsv", "IMmotion150/PFS_models.tsv"
    ren = read(rp).query("cancer == 'KIRC' and model in @sel").rename(columns={"model": "panel"})
    ren["cohort"] = "TCGA KIRC, " + ren.endpoint
    sv = read(sp)
    sen = sv.query("endpoint == 'TCGA_CDR_DSS' and scheme == 'common' and ((adjustment == 'unadjusted' and panel in [@FULL, @REST]) or (adjustment == 'proliferation' and panel == @FULL))").copy()
    sen.loc[sen.adjustment.eq("proliferation"), "panel"] = FULL_E2F
    sen = sen.assign(cohort="Şenbabaoğlu ccRCC, DSS").rename(columns={"lower": "lo", "upper": "hi"})
    sato = sv.query("endpoint == 'SATO_public_all_cause' and scheme == 'common' and ((adjustment == 'unadjusted' and panel in [@FULL, @REST]) or (adjustment == 'proliferation' and panel == @FULL))").copy()
    sato.loc[sato.adjustment.eq("proliferation"), "panel"] = FULL_E2F
    sato = sato.assign(cohort="SATO ccRCC, OS").rename(columns={"lower": "lo", "upper": "hi"})
    scan = read(sc).query("method == 'ssGSEA' and group == 'ER_known' and model in @sel and term in [@FULL, @REST]")
    scan = scan.rename(columns={"model": "panel", "lower": "lo", "upper": "hi"}).assign(cohort="SCAN-B breast, OS")
    im = read(ip).query("method == 'ssGSEA' and model in @sel and term in [@FULL, @REST]")
    im = im.rename(columns={"model": "panel", "lower": "lo", "upper": "hi"}).assign(cohort="IMmotion150 RCC, PFS")
    colsh = ["cohort", "panel", "n", "events", "HR", "lo", "hi"]
    forest = pd.concat([ren[colsh], sen[colsh], sato[colsh], scan[colsh], im[colsh]], ignore_index=True)
    assert len(forest) == 18
    record(key, "h_independent_cohorts", forest, *(f"Results/{p}" for p in [rp, sp, sc, ip]))
    cohorts = ["TCGA KIRC, OS", "TCGA KIRC, PFI", "Şenbabaoğlu ccRCC, DSS", "SATO ccRCC, OS",
               "SCAN-B breast, OS", "IMmotion150 RCC, PFS"]
    ax = panel(fig, 44, 133, 84, 36, "h", "Other clear cell renal and external cohorts", lx=1)
    for row in forest.itertuples():
        yy = cohorts.index(row.cohort) + [-.22, 0, .22][sel.index(row.panel)]
        ci(ax, row.HR, yy, row.lo, row.hi, INK[row.panel], MARK[row.panel], 3)
    ax.set_yticks(range(6), cohorts, fontsize=6)
    ax.set_ylim(5.5, -.5)
    hazard_axis(ax, (.35, 3.2), [.5, 1, 2, 3])
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    ax.text(1.03, -.95, "Patients / events", transform=tr, fontsize=5.8, fontweight="bold", va="center")
    for i, cname in enumerate(cohorts):
        q = forest.loc[forest.cohort.eq(cname) & forest.panel.eq(FULL)].iloc[0]
        ax.text(1.03, i, f"{int(q.n):,} / {int(q.events)}", transform=tr, fontsize=6, va="center")
    fig.legend(handles=key_handles(sel, 3.2), loc="upper left", bbox_to_anchor=(153 / WIDTH, 1 - 141 / fig.height_mm),
               ncol=1, handletextpad=.3, labelspacing=.6)
    export(fig, "Figure_4", key)


# ----------------------------------------------------------------------------- Figure 5

def figure_5():
    key = "Figure_5"
    fig = new_fig(130)
    gp, bp, np_ = "round04/T1/gate_by_cancer.tsv", "round04/T1/paired_bootstrap.tsv", "round04/T1/null_survival.tsv"
    gate = read(gp).query("method == 'ssGSEA' and full_status == 'ok' and rest_status == 'ok'")
    boot = read(bp).query("method == 'ssGSEA'")
    null = read(np_).query("method == 'ssGSEA' and random_type == 'delete_delta'")
    assert len(gate) == 22
    t = gate[["cancer", "endpoint", "n", "events", "delta"]].merge(
        boot[["cancer", "delta", "lo", "hi", "boot_success"]].rename(columns={"delta": "boot_delta"}), on="cancer", how="left"
    ).merge(null[["cancer", "obs", "lo", "median", "hi", "upper_p"]].rename(columns={
        "lo": "null_lo", "median": "null_median", "hi": "null_hi", "upper_p": "random_deletion_P"}), on="cancer", how="left")
    assert np.allclose(t.delta, t.obs)
    t["bootstrap_interval"] = t.boot_success.ge(900)
    assert t.bootstrap_interval.sum() == 17 and t.random_deletion_P.lt(.05).sum() == 13
    t = t.sort_values("delta").reset_index(drop=True)
    re_ = read("round04/T1/paired_random_effects.tsv").query("method == 'ssGSEA' and scope == 'all_estimable'").iloc[0]
    infl = read("round04/T1/all_estimable_meta_sensitivity.tsv").query("method == 'ssGSEA' and group == 'all_eligible'").iloc[0]
    record(key, "a_paired_attenuation_by_cancer", t, f"Results/{gp}", f"Results/{bp}", f"Results/{np_}")
    ax = panel(fig, 19, 9, 58, 103, "a", "Full − remaining log HR, 22 cancer types", lx=1)
    zero(ax, vertical=True)
    for i, r in t.iterrows():
        ax.plot([r.null_lo, r.null_hi], [i, i], color=NULLC, lw=3, alpha=.45, zorder=1)
        if r.bootstrap_interval:
            ci(ax, r.delta, i, r.lo, r.hi, INK[FULL], "o", 3)
        else:
            ax.plot(r.delta, i, "o", ms=3, mfc="white", mec=INK[FULL], mew=.8, zorder=3)
        ax.text(.74, i, f"{r.random_deletion_P:.3f}", fontsize=5.6, va="center", ha="left",
                color="black" if r.random_deletion_P < .05 else GREY)
    k = len(t)
    for yy, est, lo, hi, lab in [(k + .5, re_.estimate, re_.lo, re_.hi, "Pooled, 17 types"),
                                 (k + 1.5, infl.estimate, infl.lo, infl.hi, "Pooled, 22 (post hoc)")]:
        ci(ax, est, yy, lo, hi, INK[CYCLE], "D", 3.6)
    ax.axhline(k - .2, color="#C9CDD1", lw=.5)
    ax.set_yticks([*range(k), k + .5, k + 1.5], [*t.cancer, "Pooled, 17", "Post hoc, 22"], fontsize=6)
    ax.set_ylim(k + 2.2, -.8)
    ax.set_xlim(-.5, .72)
    ax.set_xticks([-.4, -.2, 0, .2, .4, .6])
    ax.set_xlabel("Difference in log HR per SD")
    ax.text(.74, -1.3, "P(random)", fontsize=5.6, fontweight="bold", va="center", ha="left")
    ax.text(.36, k + .5, f"I² = {re_.I2:.0f}%", fontsize=5.8, va="center")
    ax.legend(handles=[Line2D([], [], color=NULLC, lw=3, alpha=.45, label="Random 8-gene deletions, 95% range"),
                       Line2D([], [], marker="o", lw=0, ms=3, color=INK[FULL], label="Observed, paired bootstrap 95% CI"),
                       Line2D([], [], marker="o", lw=0, ms=3, mfc="white", mec=INK[FULL],
                              label="Observed, fewer than 900 bootstrap fits")],
              loc="upper left", bbox_to_anchor=(-.25, -.075), ncol=1, handletextpad=.4, labelspacing=.25)

    # b, cancers with adverse full-score association
    adv = gate.loc[gate.A].sort_values("full_HR", ascending=False).reset_index(drop=True)
    assert len(adv) == 9 and set(adv.loc[~adv.A_residual_rule, "cancer"]) == {"KIRP", "LUAD", "MESO"}
    record(key, "b_adverse_full_score_cancers", adv, f"Results/{gp}")
    ax = panel(fig, 120, 9, 57, 50, "b", "Nine cancers with adverse full-score HR", lx=104)
    for i, r in adv.iterrows():
        ci(ax, r.full_HR, i - .17, r.full_lo, r.full_hi, INK[FULL], MARK[FULL], 3)
        ci(ax, r.rest_HR, i + .17, r.rest_lo, r.rest_hi, INK[REST], MARK[REST], 3)
    labels = [f"{c}" + (" †" if not res else "") for c, res in zip(adv.cancer, adv.A_residual_rule)]
    ax.set_yticks(range(9), labels, fontsize=6)
    ax.set_ylim(8.6, -.6)
    hazard_axis(ax, (.6, 2.6), [.75, 1, 1.5, 2, 2.5])
    ax.legend(handles=key_handles([FULL, REST], 3), loc="upper center", ncol=2, handletextpad=.2,
              columnspacing=1, bbox_to_anchor=(.5, -.19))
    ax.text(.5, -.315, "† Remaining-score 95% CI > 1", transform=ax.transAxes, ha="center", va="top",
            fontsize=5.6, color="#4A5056")

    # c, robustness of the pooled estimate
    loo = read("round04/T1/leave_one_cancer_out.tsv").query("method == 'ssGSEA'")
    pf = read("round04/T1/paired_random_effects.tsv").query("method == 'ssGSEA' and scope == 'PFI_only'").iloc[0]
    cen = read("round04/T1/paired_random_effects.tsv").query("method == 'centered' and scope == 'all_estimable'").iloc[0]
    sg = read("round04/T1/signed_input_gate_sensitivity.tsv").query("method == 'ssGSEA'").iloc[0]
    rows = [("Prespecified (17)", re_.estimate, re_.lo, re_.hi),
            ("Hartung–Knapp CI", re_.estimate, re_.HK_lo, re_.HK_hi),
            ("PFI endpoints only (16)", pf.estimate, pf.lo, pf.hi),
            ("Leave one cancer out", np.nan, loo.estimate.min(), loo.estimate.max()),
            ("All 22, influence SE", infl.estimate, infl.lo, infl.hi),
            ("Mean-centred score", cen.estimate, cen.lo, cen.hi),
            ("Signed expression input", sg.estimate, sg.lo, sg.hi)]
    sens = pd.DataFrame(rows, columns=["analysis", "estimate", "lo", "hi"])
    record(key, "c_pooled_estimate_sensitivity", sens, "Results/round04/T1/paired_random_effects.tsv",
           "Results/round04/T1/leave_one_cancer_out.tsv", "Results/round04/T1/all_estimable_meta_sensitivity.tsv",
           "Results/round04/T1/signed_input_gate_sensitivity.tsv")
    ax = panel(fig, 143, 83, 34, 32, "c", None, lx=104)
    fig.text(114 / WIDTH, 1 - (83 - 1.6) / fig.height_mm, "Pooled estimate, sensitivity",
             fontsize=7, fontweight="bold", va="bottom", ha="left")
    zero(ax, vertical=True)
    for i, r in sens.iterrows():
        if np.isnan(r.estimate):
            ax.plot([r.lo, r.hi], [i, i], color=INK[CYCLE], lw=2.6, solid_capstyle="butt")
        else:
            ci(ax, r.estimate, i, r.lo, r.hi, INK[CYCLE], "D", 3)
    ax.set_yticks(range(len(sens)), sens.analysis, fontsize=6)
    ax.set_ylim(len(sens) - .5, -.5)
    ax.set_xlim(-.02, .24)
    ax.set_xticks([0, .1, .2])
    ax.set_xlabel("Pooled difference in log HR")
    export(fig, "Figure_5", key)


# ----------------------------------------------------------------------------- Figure 6

def figure_6():
    key = "Figure_6"
    fig = new_fig(64)
    bp, gp, tp = "round05/P3/by_cancer.tsv", "round05/P3/genome_rho.tsv.gz", "round05/P3/top100.tsv"
    d = read(bp)
    assert d.cancer.nunique() == 33
    full = d.loc[d.panel.eq(FULL)].copy()
    target = full.R2.median()
    example = full.iloc[(full.R2 - target).abs().argsort().iloc[0]].cancer
    gr = read(gp, usecols=["gene", "cancer", FULL, E2F, "GO_cycle"]).query("cancer == @example").dropna()
    record(key, "a_example_gene_profiles", gr, f"Results/{gp}")
    record(key, "bc_cancerwise_summary", d, f"Results/{bp}")
    record(key, "c_top100_membership", read(tp), f"Results/{tp}")
    ax = panel(fig, 14, 9, 44, 44, "a", f"Gene–score correlations, {example}", lx=1)
    other = gr.loc[~gr.GO_cycle.astype(bool)]
    cyc = gr.loc[gr.GO_cycle.astype(bool)]
    ax.scatter(other[E2F], other[FULL], s=1.2, color="#B9BEC3", lw=0, alpha=.6, rasterized=True, zorder=1)
    ax.scatter(cyc[E2F], cyc[FULL], s=1.6, color=INK[CYCLE], lw=0, alpha=.7, rasterized=True, zorder=2)
    r2 = full.set_index("cancer").loc[example, "R2"]
    r_val = full.set_index("cancer").loc[example, "r"]
    ax.text(.04, .96, f"r = {r_val:.2f}, R² = {r2:.2f}", transform=ax.transAxes, va="top", fontsize=6.1)
    ax.set(xlim=(-1, 1), ylim=(-1, 1), xticks=[-1, 0, 1], yticks=[-1, 0, 1])
    zero(ax)
    zero(ax, vertical=True)
    ax.set_xlabel("Gene correlation with E2F score")
    ax.set_ylabel("Gene correlation with Th2 (26)")
    ax.legend(handles=[Line2D([], [], marker="o", lw=0, ms=2.6, color=INK[CYCLE], label="GO cell cycle"),
                       Line2D([], [], marker="o", lw=0, ms=2.6, color="#B9BEC3", label="Other genes")],
              loc="lower right", handletextpad=.1, borderaxespad=.2)
    keys = [FULL, CYCLE, REST, PANT]
    names = ["Full\n(26)", "Cell\ncycle (8)", "Rem.\n(18)", "Pan-T"]
    for letter, col, x, title, ylab, ylim, ticks, fmt, ty in [
            ("b", "R2", 80, "Similarity to E2F profile", "R² with E2F profile", (-.02, 1.15), [0, .5, 1], "{:.2f}", 1.05),
            ("c", "top100_GO", 136, "Cell-cycle genes in top 100", "GO cell-cycle genes (n)", (-2, 97), [0, 40, 80], "{:.0f}", 88)]:
        ax = panel(fig, x, 9, 41, 44, letter, title, lx=x - 13)
        for i, p in enumerate(keys):
            sub = d.loc[d.panel.eq(p)].reset_index(drop=True)
            v = sub[col].to_numpy()
            xs = i + spread(len(v), .42)
            ax.scatter(xs, v, s=7, marker=MARK[p], color=INK[p], alpha=.7, lw=0, zorder=2)
            ax.hlines(np.median(v), i - .3, i + .3, color="black", lw=1.1, zorder=3)
            ax.text(i, ty, fmt.format(np.median(v)), ha="center", va="bottom", fontsize=5.8)
            if letter == "b" and p == PANT:
                idx = int(sub.index[sub.cancer.eq("THYM")][0])
                ax.annotate("THYM", xy=(xs[idx], v[idx]), xytext=(-5, 0), textcoords="offset points",
                            fontsize=5.4, color="#5E666D", ha="right", va="center")
        ax.set_xticks(range(4), names, fontsize=6)
        ax.tick_params(axis="x", length=0)
        ax.set(xlim=(-.55, 3.55), ylim=ylim, yticks=ticks)
        ax.set_ylabel(ylab)
    export(fig, "Figure_6", key)


# ----------------------------------------------------------------------------- Figure 7

def figure_7():
    key = "Figure_7"
    fig = new_fig(70)
    gp, rp = P1 + "grades.tsv", P1 + "pooled_tracking.tsv"
    allg = read(gp).query("scenario == 'native'").copy()
    ref = read(rp).query("scenario == 'native' and reference == 'malignant_E2F'")
    ref = ref.rename(columns={k: f"malignant_E2F_{k}" for k in ["cohorts", "rho", "lo", "hi"]})
    d = allg.merge(ref.drop(columns=["scenario", "reference"]), on="signature", how="left", validate="one_to_one")
    d["evaluable"] = d.grade.isin(["A", "B", "C"])
    d = d.drop(columns="grade").rename(columns={"rho": "target_rho", "lo": "target_lo", "hi": "target_hi"})
    e = d.loc[d.evaluable]
    assert len(d) == 364 and len(e) == 340 and e.target_rho.ge(.5).sum() == 266
    assert set(e.loc[e.malignant_E2F_rho.ge(.3), "signature"]) == {TH2, PAN_TH2, PRO_B}
    record(key, "ab_signature_coordinates", d, f"Results/{gp}", f"Results/{rp}")
    specs = [("a", 15, "Target-lineage RNA share and tracking", "target", "target_rho",
              "Signature RNA from target lineage (%)", "Tracking of target-cell fraction (ρ)"),
             ("b", 106, "Target tracking and malignant-cell E2F", "target_rho", "malignant_E2F_rho",
              "Tracking of target-cell fraction (ρ)", "Tracking of malignant-cell E2F (ρ)")]
    for letter, x, title, xc, yc, xl, yl in specs:
        ax = panel(fig, x, 9, 70, 46, letter, title, lx=x - 14)
        xs = 100 * e[xc] if xc == "target" else e[xc]
        ax.scatter(xs, e[yc], s=7, color="#6B8193", alpha=.45, lw=0, zorder=2)
        if letter == "a":
            zero(ax, .5, color=GREY)
            zero(ax, 20, vertical=True, color=GREY)
            ax.set(xlim=(-3, 101), ylim=(-.42, 1.04))
            ax.text(100, .53, "ρ = 0.5", ha="right", va="bottom", fontsize=5.6, color=GREY)
            ax.text(21.5, -.38, "20% target RNA\n(90/157 < 20% have ρ ≥ 0.5)", ha="left", va="bottom",
                    fontsize=5.3, color=GREY, linespacing=1.15)
        else:
            zero(ax, .5, vertical=True, color=GREY)
            zero(ax, .3, color=GREY)
            ax.set(xlim=(-.42, 1.02), ylim=(-.62, .56))
            ax.text(1.0, .315, "ρ = 0.3", ha="right", va="bottom", fontsize=5.6, color=GREY)
            ax.text(.98, -.6, f"{int(e.target_rho.ge(.5).sum())} of 340 ≥ 0.5", ha="right", va="bottom",
                    fontsize=5.6, color=GREY)
        ann = [
            (TH2, "Bindea/PanImmune Th2", "o", INK[CYCLE], (10, -12) if letter == "a" else (12, 7)),
            (PRO_B, "xCell pro-B", "D", INK[E2F], (10, -10) if letter == "a" else (-9, -9)),
            (BIND_T, "Bindea pan-T", "s", "#2E3338", (-6, 10) if letter == "a" else (-16, 16)),
        ]
        if letter == "b":
            ann.append((CHAR_TH2, "Charoentong Th2", "^", INK[REST], (12, 5)))
        for sig, name, mk, col, off in ann:
            p = e.loc[e.signature.eq(sig)].iloc[0]
            xx = 100 * p[xc] if xc == "target" else p[xc]
            ax.scatter(xx, p[yc], s=24, facecolor="white", edgecolor=col, marker=mk, lw=1.2, zorder=4)
            ax.annotate(name, xy=(xx, p[yc]), xytext=off, textcoords="offset points", fontsize=6, color=col,
                        ha="left" if off[0] > 0 else "right", va="center", zorder=5,
                        bbox={"fc": "white", "ec": "none", "alpha": .85, "pad": .6},
                        arrowprops={"arrowstyle": "-", "color": col, "lw": .6, "shrinkA": 0, "shrinkB": 3})
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)
    export(fig, "Figure_7", key)


# ----------------------------------------------------------------------------- Supplementary Figure 1

def supplementary_figure_1():
    key = "Supplementary_Figure_1"
    fig = new_fig(68)
    pts, summ, agr = ("three_cohorts/Sen2016/figure3b_KIRC_published_scores_mutations.tsv",
                      "three_cohorts/Sen2016/figure3b_KIRC_summary.tsv",
                      "three_cohorts/Sen2016/historical_GSVA_agreement.tsv")
    sn = read(pts).dropna(subset=["missense", FULL])
    sr = read(summ).iloc[0]
    sa = read(agr).query("input == 'KIRC_HiSeqV2' and panel == @FULL").iloc[0]
    assert len(sn) == sr.n == 412
    record(key, "a_published_Th2_missense", sn[["patient", FULL, "missense"]], f"Results/{pts}")
    record(key, "a_summary", pd.DataFrame([sr]), f"Results/{summ}")
    record(key, "a_historical_score_agreement", pd.DataFrame([sa]), f"Results/{agr}")
    ax = panel(fig, 16, 9, 66, 42, "a", "Published Th2 score and missense mutations", lx=1)
    ax.scatter(np.log10(1 + sn.missense), sn[FULL], s=7, color=INK[FULL], alpha=.45, lw=0)
    ax.set_xticks(np.log10(1 + np.array([0, 1, 10, 30, 100])), ["0", "1", "10", "30", "100"])
    ax.set_ylim(-.065, .155)
    ax.set_xlabel("Missense mutations per tumour")
    ax.set_ylabel("Published Th2 score")
    ax.text(.03, .97, f"ρ = {sr.rho:.3f} (n = {int(sr.n)})".replace("-", "−")
            + f"\nScore replay ρ = {sa.spearman:.4f} (n = {int(sa.n)})", transform=ax.transAxes, va="top", fontsize=5.9,
            bbox={"fc": "white", "ec": "none", "alpha": .85, "pad": 1.2})
    sp = "three_cohorts/Sen2016/survival.tsv"
    sv = read(sp).query("endpoint == 'TCGA_CDR_DSS' and scheme == 'common' and panel in [@FULL, @CYCLE, @REST]")
    adj = [("unadjusted", "Unadjusted"), ("proliferation", "E2F"), ("purity", "Purity"),
           ("proliferation_purity", "E2F + purity"), ("clinical", "Clinical"),
           ("clinical_proliferation_purity", "Clinical + E2F + purity")]
    record(key, "b_senbabaoglu_DSS_models", sv, f"Results/{sp}")
    ax = panel(fig, 118, 9, 59, 42, "b", "Disease-specific survival, 382 patients", lx=96)
    for i, (a_, name) in enumerate(adj):
        for off, p in zip([-.22, 0, .22], [FULL, CYCLE, REST]):
            r = sv.loc[sv.adjustment.eq(a_) & sv.panel.eq(p)].iloc[0]
            ci(ax, r.HR, i + off, r.lower, r.upper, INK[p], MARK[p], 2.8)
    ax.set_yticks(range(len(adj)), [n for _, n in adj], fontsize=6)
    ax.set_ylim(len(adj) - .5, -.5)
    hazard_axis(ax, (.75, 2.3), [.8, 1, 1.5, 2])
    ax.legend(handles=key_handles([FULL, CYCLE, REST], 3), loc="upper center", bbox_to_anchor=(.4, -.2), ncol=3,
              handletextpad=.2, columnspacing=.9)
    export(fig, "Supplementary_Figure_1", key)


BUILDERS = {1: figure_1, 2: figure_2, 3: figure_3, 4: figure_4, 5: figure_5, 6: figure_6, 7: figure_7,
            0: supplementary_figure_1}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("numbers", type=int, nargs="*")
    args = parser.parse_args()
    for number in args.numbers or [1, 2, 3, 4, 5, 6, 7, 0]:
        BUILDERS[number]()
        print("rendered", "Supplementary Figure 1" if number == 0 else f"Figure {number}", flush=True)
