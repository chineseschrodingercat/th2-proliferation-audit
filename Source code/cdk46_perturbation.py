"""Three public drug perturbation series with a same-line contrast and RB1 interaction."""
import gzip
import json
import re

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.special import gamma, ndtr
from scipy.stats import nct, rankdata, t

from definitions import DERIVED, RAW, ROOT, GeneMap
from renal_scores import score

OUT = ROOT/"Results/cdk46"
STUDIES = ("GSE307843","GSE99060","GSE125215")


def metadata(path, acc):
    blocks = gzip.open(path,"rt",encoding="utf-8").read().split("^SAMPLE = ")[1:]
    rows = []
    for block in blocks:
        gsm = block.splitlines()[0].strip()
        chars = dict(re.findall(r"^!Sample_characteristics_ch1 = ([^:]+): (.*)$",block,re.M))
        desc = re.findall(r"^!Sample_description = (.*)$",block,re.M)
        title = re.search(r"^!Sample_title = (.*)$",block,re.M)[1].strip()
        line = chars["cell line"].split(" breast carcinoma")[0]
        genotype = chars.get("genotype","parental_line")
        if acc=="GSE307843":
            drug = chars["treatment"]
            tag = "_sgRB" if genotype=="RB1 knockout" else ""
            treatment = "DMSO" if drug=="DMSO" else "LY"
            rep = int(chars["replicate"].removeprefix("rep"))
            key = f"MCF7{tag}_{treatment}_5days_Rep{rep}"
            dose = 0 if drug=="DMSO" else .5
            hours = 120
        elif acc=="GSE99060":
            key = desc[0].strip()
            drug = "DMSO" if chars["agent"]=="control" else "Abemaciclib"
            dose = 0 if drug=="DMSO" else (.25 if line=="MCF7" else .5)
            if drug!="DMSO": assert "7 days" in title.lower()
            hours = 168
        else:
            key = next(v.removeprefix("well: ") for v in desc if v.startswith("well: "))
            drug = chars["drug treatment"]
            hours = float(chars["time (hours)"])
            dose = float(chars["concentration (um)"])
        decision = ("exclude_PDX" if line.startswith("PDX") else
                    "exclude_nonselective_drug" if drug=="Alvocidib" else "include")
        rows.append((acc,gsm,key,title,line,genotype,drug,dose,hours,decision))
    return pd.DataFrame(rows,columns="study GSM key title cell_line genotype drug dose_uM hours decision".split())


def d_ci(stat, df, multiplier, level):
    def cdf(nc):
        p = nct.cdf(stat,df,nc)
        if np.isfinite(p):
            return p
        # T=(Z+nc)/sqrt(V/df), V~chi-square(df). Integrate over sqrt(V)
        # where the library's tail calculation loses precision.
        factor=2**(1-df/2)/gamma(df/2)
        return quad(lambda z: factor*z**(df-1)*np.exp(-z*z/2)*ndtr(stat*z/np.sqrt(df)-nc),
                    0, max(20,4*np.sqrt(df)), epsabs=1e-12)[0]
    def solve(prob):
        bound=8+abs(stat)*4
        return brentq(lambda nc:cdf(nc)-prob,-bound,bound)
    alpha = 1-level
    return solve(1-alpha/2)*multiplier, solve(alpha/2)*multiplier


def compare(drug, vehicle):
    a,b = np.array(drug),np.array(vehicle)
    na,nb = len(a),len(b)
    v,w = a.var(ddof=1),b.var(ddof=1)
    delta = a.mean()-b.mean()
    sp = np.sqrt(((na-1)*v+(nb-1)*w)/(na+nb-2))
    se = np.sqrt(v/na+w/nb)
    if se<=0 or sp<=0:
        return dict(delta=delta,raw_low95=np.nan,raw_high95=np.nan,d=np.nan,
                    d_low95=np.nan,d_high95=np.nan,d_low90=np.nan,d_high90=np.nan,equivalent_05=False)
    welch_df = se**4/((v/na)**2/(na-1)+(w/nb)**2/(nb-1))
    margin=t.ppf(.975,welch_df)*se
    multiplier = np.sqrt(1/na+1/nb)
    d = delta/sp
    lo,hi = d_ci(d/multiplier,na+nb-2,multiplier,.95)
    l90,h90 = d_ci(d/multiplier,na+nb-2,multiplier,.90)
    return dict(delta=delta,raw_low95=delta-margin,raw_high95=delta+margin,d=d,
                d_low95=lo,d_high95=hi,d_low90=l90,d_high90=h90,equivalent_05=(l90>-.5 and h90<.5))


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    panels=json.loads((DERIVED/"renal_panels.json").read_bytes())
    gm=GeneMap()
    h=pd.read_csv(RAW/"HGNC/hgnc_complete_set.txt",sep="\t",dtype=str).fillna("")
    h=h[h.ensembl_gene_id.ne("") & h.status.eq("Approved")]
    h=h[~h.ensembl_gene_id.duplicated(keep=False)]
    ens=dict(zip(h.ensembl_gene_id,h.symbol))
    all_md,all_scores,cover,results,interactions=[],[],[],[],[]
    for acc in STUDIES:
        base=RAW/"CDK46"/acc
        meta=metadata(base/f"{acc}_family.soft.gz",acc)
        assert meta.GSM.is_unique and meta.key.is_unique
        matrix=next(p for p in base.glob("*.gz") if "_family" not in p.name)
        raw=pd.read_csv(matrix,sep="\t" if acc=="GSE99060" else ",",index_col=0)
        assert set(raw.columns)==set(meta.key)
        all_md.append(meta.copy())
        meta=meta[meta.decision.eq("include")].set_index("key",verify_integrity=True)
        raw=raw[meta.index].astype(float)
        assert np.isfinite(raw.values).all() and raw.values.min()>=0
        library=raw.sum(axis=0)
        symbols=[ens.get(str(g).split(".")[0],"") if str(g).startswith("ENSG") else gm.resolve(str(g))[0] for g in raw.index]
        raw=raw.set_axis(symbols)
        mapped=raw.loc[raw.index!=""].groupby(level=0,sort=True).sum()
        ranks=rankdata(mapped.values,axis=0)
        log=np.log2(1+1e6*mapped.div(library,axis=1))
        for panel,genes in panels.items():
            hit=mapped.index.intersection(genes)
            cov=len(hit)/len(genes)
            positive=mapped.loc[hit].gt(0).any(axis=1)
            cover.append((acc,panel,len(genes),len(hit),int(positive.sum()),",".join(sorted(set(genes)-set(hit))),
                          ",".join(hit[~positive]),len(mapped),cov>=.8))
            for method,values in [("ssGSEA",score(ranks,mapped.index.get_indexer(hit))),
                                  ("mean_logCPM",log.loc[hit].mean(axis=0).to_numpy())]:
                d=meta.copy().assign(panel=panel,method=method,score=values,coverage=cov,eligible=cov>=.8)
                all_scores.append(d.reset_index())
                for (line,genotype),cell in d.groupby(["cell_line","genotype"]):
                    control=cell.loc[cell.drug.eq("DMSO"),"score"]
                    for (drug,dose),group in cell[cell.drug.ne("DMSO")].groupby(["drug","dose_uM"]):
                        assert min(len(group),len(control))>=2
                        primary=(line=="MCF7" and genotype!="RB1 knockout" and drug=="Abemaciclib"
                                 and dose=={"GSE125215":.3,"GSE307843":.5,"GSE99060":.25}[acc])
                        results.append(dict(study=acc,method=method,panel=panel,cell_line=line,genotype=genotype,
                            drug=drug,dose_uM=dose,hours=group.hours.iloc[0],n_drug=len(group),n_vehicle=len(control),
                            vehicle_mean=control.mean(),treated_mean=group.score.mean(),primary=primary,
                            eligible=cov>=.8,**compare(group.score,control)))
                if acc=="GSE307843":
                    means=d.groupby(["genotype","drug"]).score.mean()
                    term=(means["Parent","Abemaciclib"]-means["Parent","DMSO"]
                          -means["RB1 knockout","Abemaciclib"]+means["RB1 knockout","DMSO"])
                    cells=d.groupby(["genotype","drug"]).score
                    resid=d.score-cells.transform("mean")
                    df=len(d)-4
                    se=np.sqrt(sum(resid**2)/df*sum(1/cells.size()))
                    interactions.append((panel,method,term,term-t.ppf(.975,df)*se,term+t.ppf(.975,df)*se,
                                         df,2*t.sf(abs(term/se),df),cov>=.8))
    md=pd.concat(all_md)
    assert md.GSM.is_unique
    md.to_csv(OUT/"samples.tsv",sep="\t",index=False)
    pd.concat(all_scores).to_csv(OUT/"scores.tsv",sep="\t",index=False)
    pd.DataFrame(cover,columns="study panel defined present detected missing all_zero background_genes eligible".split()).to_csv(
        OUT/"coverage.tsv",sep="\t",index=False)
    res=pd.DataFrame(results)
    res.to_csv(OUT/"contrasts.tsv",sep="\t",index=False)
    pd.DataFrame(interactions,columns="panel method parent_minus_KO_delta low95 high95 df p eligible".split()).to_csv(
        OUT/"RB1_interaction.tsv",sep="\t",index=False)
    print(res[res.primary & res.method.eq("ssGSEA")][["study","panel","eligible","d","d_low95","d_high95"]].round(2).to_string(index=False))


if __name__=="__main__":
    main()

