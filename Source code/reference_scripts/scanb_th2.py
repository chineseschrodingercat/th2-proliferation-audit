import gzip, csv, sys, numpy as np, pandas as pd
from scipy.stats import spearmanr
d='/home/claude/r03_data/scanb/'
TH2="PMCH AHI1 PTGIS CXCR6 EVI5 IL26 MB NEIL3 GSTA4 PHEX SMAD2 CENPF ANK1 ADCY1 LAIR2 SNRPD1 MICAL2 DHFR WDHD1 BIRC5 SLC39A14 HELLS LIMA1 CDC25C CDC7 GATA3".split()
CC8="NEIL3 CENPF DHFR WDHD1 BIRC5 HELLS CDC25C CDC7".split()
PROL="CCNB1 CDC20 NUF2 CEP55 NDC80 MKI67 PTTG1 RRM2 TYMS UBE2C".split()
TC="CD3D CD3E CD3G CD2 CD247 CD8A".split()
need=set(TH2+PROL+TC+['ESR1'])
rows={}
with gzip.open(d+'GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz','rt') as f:
    r=csv.reader(f); hdr=next(r)
    for row in r:
        if row[0] in need: rows[row[0]]=np.array(row[1:],float)
X=pd.DataFrame(rows,index=hdr[1:])
print('genes found',X.shape, 'missing',sorted(need-set(X.columns)))
# clinical
cl={}
for fn in ['GSE96058-GPL11154_series_matrix.txt.gz','GSE96058-GPL18573_series_matrix.txt.gz']:
    titles=None; ch={}
    for line in gzip.open(d+fn,'rt'):
        if line.startswith('!Sample_title'): titles=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
        if line.startswith('!Sample_characteristics_ch1'):
            vals=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
            k=vals[0].split(':')[0]
            ch[k]=[v.split(': ',1)[1] if ': ' in v else None for v in vals]
    df=pd.DataFrame(ch,index=titles); cl[fn]=df
C=pd.concat(cl.values()); C=C[~C.index.duplicated()]
print('clinical',C.shape)
X=X.loc[[i for i in X.index if i in C.index and 'repl' not in i]]
C=C.loc[X.index]
Z=(X-X.mean())/X.std()
def sc(g): return Z[[x for x in g if x in Z.columns]].mean(1)
S=pd.DataFrame({'Th2':sc(TH2),'Th2_noCC':sc([g for g in TH2 if g not in CC8]),'CC8':sc(CC8),'Prolif':sc(PROL),'Tcell':sc(TC),'GATA3':Z['GATA3'],'ESR1':Z['ESR1']})
print('n samples',len(S))
print('Spearman matrix (all):'); print(S.corr(method='spearman').round(2))
er=pd.to_numeric(C['er status'],errors='coerce')
for lab,m in [('ER+',er==1),('ER-',er==0)]:
    print(lab,'n',m.sum(),'Spearman Th2~Prolif',round(spearmanr(S.Th2[m],S.Prolif[m])[0],2),'Th2_noCC~Prolif',round(spearmanr(S.Th2_noCC[m],S.Prolif[m])[0],2),'Th2~Tcell',round(spearmanr(S.Th2[m],S.Tcell[m])[0],2))
from lifelines import CoxPHFitter
C['os']=pd.to_numeric(C['overall survival days'],errors='coerce'); C['ev']=pd.to_numeric(C['overall survival event'],errors='coerce'); C['age']=pd.to_numeric(C['age at diagnosis'],errors='coerce')
for lab,m in [('all',er.notna()),('ER+',er==1),('ER-',er==0)]:
    for cov in [['Th2'],['Th2_noCC'],['CC8'],['Prolif'],['Th2','Prolif'],['Th2_noCC','Prolif']]:
        D=pd.concat([S[cov].apply(lambda s:(s-s.mean())/s.std()),C[['os','ev','age']]],axis=1)[m].dropna()
        cph=CoxPHFitter().fit(D,'os','ev')
        res='; '.join(f"{c} HR={np.exp(cph.params_[c]):.2f}({np.exp(cph.confidence_intervals_.loc[c].iloc[0]):.2f}-{np.exp(cph.confidence_intervals_.loc[c].iloc[1]):.2f})" for c in cov)
        print(f"{lab} n={len(D)} ev={int(D.ev.sum())} age-adj per SD: {res}")
