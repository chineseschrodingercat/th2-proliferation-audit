"""Draw the median-split survival reconstruction and per-patient UMI compositions."""
import argparse
import os
import sys
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from definitions import ROOT

OUT = ROOT/"Results/renal_followup"
FIG = OUT/"figures"
QA = OUT/"figure_qa"
mpl.rcParams.update({"font.family":"Arial","font.size":8,"axes.titlesize":9,"axes.linewidth":1,
    "xtick.major.width":.8,"ytick.major.width":.8,"xtick.major.size":3.5,"ytick.major.size":3.5,
    "xtick.major.pad":3,"ytick.major.pad":3,"svg.fonttype":"none","pdf.fonttype":42,
    "svg.hashsalt":"S09-dec04","axes.unicode_minus":False})
ORDER = ["Tumor","Stroma_vascular","Myeloid","T_cells","B_plasma","Unassigned"]
COLOR = ["#32798A","#9CC3B7","#DEAC62","#9A68A3","#8295B5","#D9D9D9"]


def frame():
    fig,axes = plt.subplots(2,2,figsize=(178/25.4,127/25.4))
    fig.subplots_adjust(left=.12,right=.985,top=.90,bottom=.17,wspace=.27,hspace=.60)
    for letter,ax in zip("abcd",axes.flat):
        ax.text(-.15,1.07,letter,transform=ax.transAxes,weight="bold",fontsize=10)
        ax.spines[:].set_linewidth(1)
        ax.tick_params(direction="out",top=False,right=False)
    return fig,axes


def export(fig,name,proofs):
    fig.canvas.draw()
    skill_dir = Path(os.environ.get("S09_FIGURE_SKILL",Path.home()/".codex/skills/nature-figure"))/"scripts"
    if skill_dir.is_dir():
        sys.path.insert(0,str(skill_dir))
        from audit_panel_alignment import require_matplotlib_panel_alignment
        require_matplotlib_panel_alignment(fig,json_out=QA/(name+"_alignment.json"))
    fig.savefig(FIG/(name+".svg"),metadata={"Date":None})
    fig.savefig(FIG/(name+".png"),dpi=600,facecolor="white")
    if proofs:
        proofs.mkdir(exist_ok=True,parents=True)
        fig.savefig(proofs/(name+".pdf"))
    plt.close(fig)


def survival(proofs):
    km = pd.read_csv(OUT/"figure6C_km.tsv",sep="\t")
    summary = pd.read_csv(OUT/"figure6C_counts.tsv",sep="\t")
    fig,axes=frame()
    groups = [("ccRCC","Clear cell RCC"),("PRCC","Papillary RCC"),("ChRCC","Chromophobe RCC"),
              ("Type2_histology","Histological type 2 PRCC")]
    colors = ["#366F83","#B45740"]
    for i,(ax,(key,title)) in enumerate(zip(axes.flat,groups)):
        info=summary[(summary.group==key)&(summary.score=="Th2_full")&(~summary.include_zero)].iloc[0]
        for high,col in zip([False,True],colors):
            tab=km[(km.group==key)&(km.high==high)]
            ax.step(tab.time/365.25,tab.survival*100,where="post",color=col,lw=1.1,ls="-" if high else "--")
            cen=tab[tab.censors.gt(0)]
            ax.plot(cen.time/365.25,cen.survival*100,"|",color=col,ms=3,mew=.55)
        ax.set(xlim=(0,17),ylim=(0,103),xticks=[0,4,8,12,16],yticks=[0,25,50,75,100])
        ax.set_title(f"{title} (n = {int(info.n)})",loc="left",pad=5)
        if i%2==0: ax.set_ylabel("Overall survival (%)")
        if i>=2: ax.set_xlabel("Time since nephrectomy (years)")
    fig.legend([Line2D([],[],color=colors[0],ls="--"),Line2D([],[],color=colors[1])],
        ["Low Th2 score","High Th2 score"],loc="lower center",bbox_to_anchor=(.55,.008),ncol=2,frameon=False)
    export(fig,"ricketts_survival",proofs)


def sources(proofs):
    d=pd.read_csv(ROOT/"Results/renal_cell_sources/panel_sources.tsv",sep="\t")
    d=d[d.group!="No_annotation"]
    fig,axes=frame()
    patients=sorted(d.loc[d.histology=="ccRCC","patient"].unique())+sorted(d.loc[d.histology=="chRCC","patient"].unique())
    panels=[("Th2_full","library_UMI","All UMIs in annotated cells"),("Th2_full","panel_UMI","Full Th2 signature"),
            ("Th2_candidate8","panel_UMI","Eight candidate genes"),("Th2_remaining","panel_UMI","Remaining 18 genes")]
    for i,(ax,(key,value,title)) in enumerate(zip(axes.flat,panels)):
        tab=d[d.panel==key].pivot(index="patient",columns="group",values=value).reindex(index=patients,columns=ORDER)
        prop=tab.div(tab.sum(axis=1),axis=0)*100
        bottom=np.zeros(len(prop))
        for group,color in zip(ORDER,COLOR):
            ax.bar(np.arange(8),prop[group],bottom=bottom,width=.78,facecolor=color,lw=0)
            bottom+=prop[group].to_numpy()
        ax.axvline(6.5,lw=.75,ls=":",color="black")
        ax.set(xlim=(-.6,7.6),ylim=(0,100),yticks=[0,25,50,75,100],xticks=range(8))
        ax.set_xticklabels([p.removeprefix("SS_") for p in patients],rotation=45,ha="right",fontsize=7)
        ax.set_title(title,loc="left",pad=5)
        if i%2==0: ax.set_ylabel("UMI share (%)")
    fig.legend([Patch(facecolor=c) for c in COLOR],["Tumor","Stromal / vascular","Myeloid","T cell","B / plasma","Unassigned"],
        loc="lower center",bbox_to_anchor=(.55,.010),ncol=6,frameon=False,fontsize=7,handlelength=1.1,columnspacing=1.3)
    export(fig,"renal_cell_sources",proofs)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--proofs",type=Path)
    args=parser.parse_args()
    FIG.mkdir(exist_ok=True);QA.mkdir(exist_ok=True)
    survival(args.proofs)
    sources(args.proofs)

