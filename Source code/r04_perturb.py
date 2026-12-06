import csv,gzip,io,re,tarfile
import numpy as np
import pandas as pd
from scipy.stats import rankdata,t
from r04_common import *
from cdk46_perturbation import compare,d_ci
from renal_scores import score
D=OUT/"T5";D.mkdir(exist_ok=True)

def neo():
    b=BASE/"GSE93204";p=next(b.glob("*matrix*"))
    attr={}
    with gzip.open(p,"rt") as f:
        for row in csv.reader(f,delimiter="\t"):
            if not row:continue
            if row[0]=="!Sample_geo_accession":attr["gsm"]=row[1:]
            if row[0]=="!Sample_title":attr["title"]=row[1:]
            if row[0]=="!Sample_characteristics_ch2":
                name=row[1].partition(": ")[0];attr[name]=[s.partition(": ")[2] for s in row[1:]]
            if row[0]=="!series_matrix_table_begin":break
        matrix=pd.read_csv(f,sep="\t",index_col=0,skipfooter=1,engine="python")
    md=pd.DataFrame(attr)
    md["visit"]=md.treatment.str.strip().str.upper().str.replace(r"[_ -]?REDO$","",regex=True)
    md["patient"]=md["patient id"].astype(str)
    md["eligible_visit"]=md.visit.isin(["C1D1","C1D15"])
    picked=md[md.eligible_visit].sort_values("title").drop_duplicates(["patient","visit"])
    wide=picked.pivot(index="patient",columns="visit",values="gsm").dropna()
    assert len(wide)==23 and set(md.gsm)==set(matrix.columns)
    md["in_pair"]=md.gsm.isin(wide.to_numpy().ravel());md.to_csv(D/"Neo_sample_flow.tsv",sep="\t",index=False)
    txt=(b/"GPL6480.soft").read_text(encoding="utf-8",errors="replace")
    ann=pd.read_csv(io.StringIO(txt.split("!platform_table_begin")[1].split("!platform_table_end")[0].strip()),sep="\t",dtype=str,keep_default_na=False).set_index("ID")
    gm=GeneMap();lookup={k:gm.resolve(s,e)[0] for k,s,e in zip(ann.index,ann.GENE_SYMBOL,ann.GENE)}
    matrix.index=matrix.index.astype(str).map(lookup).fillna("")
    matrix=matrix[matrix.index!=""].groupby(level=0).mean()
    sets=dict(CORE,T_cells=["CD3D","CD3E","CD3G","CD2","CD247"])
    rows=[]
    for patient,r in wide.iterrows():
        frame=matrix[r.tolist()].dropna()
        es,_,n=score_sets(frame,sets,center=False)
        for i,(name,gs) in enumerate(sets.items()):
            hit=frame.index.intersection(gs); avg=frame.loc[hit].mean()
            for method,v in [("ssGSEA",es[i]),("ssGSEA_scaled",es[i]/len(frame)),("mean_log_ratio",avg.values)]:
                rows.append((patient,r.C1D1,r.C1D15,name,method,len(frame),len(gs),len(hit),",".join(hit),len(hit)>=.8*len(gs),v[0],v[1],v[1]-v[0]))
    pairs=pd.DataFrame(rows,columns="patient D1 D15 panel method background defined present members eligible before after delta".split())
    pairs.to_csv(D/"Neo_pairs.tsv",sep="\t",index=False)
    result=[]
    for (k,m),d in pairs.groupby(["panel","method"]):
        for label,x in [("strict",d[d.eligible].delta),("all_measured_sensitivity",d.delta)]:
            n=len(x);mean=x.mean();sd=x.std(ddof=1);se=sd/np.sqrt(n) if n>1 else np.nan
            lo=hi=pv=dl=dh=dz=np.nan
            if n>=2 and sd>0:
                dz=mean/sd;lo=mean-t.ppf(.975,n-1)*se;hi=mean+t.ppf(.975,n-1)*se
                pv=2*t.sf(abs(mean/se),n-1);dl,dh=d_ci(mean/se,n-1,1/np.sqrt(n),.9)
            result.append((k,m,label,n,mean,lo,hi,pv,dz,dl,dh,bool(dl>-.5 and dh<.5) if n>=2 else None))
    pd.DataFrame(result,columns="panel method analysis n change lo hi p dz dz_lo90 dz_hi90 equivalent".split()).to_csv(D/"Neo_results.tsv",sep="\t",index=False)

def third_lab():
    base=BASE/"GSE145316";rows=[]
    for block in gzip.open(next(base.glob("*family*")),"rt").read().split("^SAMPLE = ")[1:]:
        gsm=block.splitlines()[0].strip()
        chars=dict(re.findall(r"^!Sample_characteristics_ch1 = ([^:]+): (.*)$",block,re.M))
        rows.append((gsm,chars["genotype"],chars["agent"]))
    md=pd.DataFrame(rows,columns=["gsm","genotype","drug"]).set_index("gsm",verify_integrity=True)
    counts={}
    with tarfile.open(next(base.glob("*.tar"))) as tar:
        for m in tar:
            with gzip.GzipFile(fileobj=tar.extractfile(m)) as h:
                d=pd.read_csv(h,sep="\t",index_col=0)
                counts[m.name.split("_")[0]]=d.iloc[:,0].groupby(level=0).sum()
    x=pd.DataFrame(counts);assert set(x)==set(md.index) and x.notna().all().all()
    gm=GeneMap();x.index=[gm.resolve(str(v))[0] for v in x.index];x=x[x.index!=""].groupby(level=0).sum()
    sets={**CORE,"G2M_CHECKPOINT":P["G2M_CHECKPOINT"]}
    log=np.log2(1+1e6*x.div(x.sum()))
    a,mean,k=score_sets(log,sets,center=False)
    details=[];inter=[];samples=[]
    for meth,block in [("ssGSEA",a),("mean_logCPM",mean)]:
        for i,(panel,gs) in enumerate(sets.items()):
            d=md.loc[x.columns].copy();d["score"]=block[i]
            samples.append(d.assign(method=meth,panel=panel))
            eff=[]
            for group,sub in d.groupby("genotype"):
                treated=sub[sub.drug!="DMSO"].score;control=sub[sub.drug=="DMSO"].score
                assert len(treated)==len(control)==2
                res=compare(treated,control)
                details.append(dict(method=meth,panel=panel,measured=int(k[i]),defined=len(gs),genotype=group,n_drug=2,n_control=2,**res))
            groups=d.groupby(["genotype","drug"]).score
            means=groups.mean(); diff=(means["wild type","Palbociclib"]-means["wild type","DMSO"])-(means["RB Knockout","Palbociclib"]-means["RB Knockout","DMSO"])
            se=np.sqrt(((d.score-groups.transform("mean"))**2).sum()/4*2)
            inter.append((meth,panel,diff,diff-t.ppf(.975,4)*se,diff+t.ppf(.975,4)*se,2*t.sf(abs(diff/se),4)))
    pd.concat(samples).to_csv(D/"GSE145316_scores.tsv",sep="\t")
    pd.DataFrame(details).to_csv(D/"GSE145316_effects.tsv",sep="\t",index=False)
    pd.DataFrame(inter,columns="method panel WT_minus_KO lo hi p_interaction".split()).to_csv(D/"GSE145316_interactions.tsv",sep="\t",index=False)
if __name__=="__main__":neo();third_lab()

