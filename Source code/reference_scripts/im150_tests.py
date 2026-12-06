import pandas as pd, numpy as np, sys
d=sys.argv[1]
X=pd.read_csv(f'{d}/data_mrna_seq_tpm.txt',sep='\t',index_col=0)
X=X[~X.index.duplicated()]
L=np.log2(X.astype(float)+1)
print('matrix',L.shape)
th2=['PMCH','AHI1','PTGIS','CXCR6','EVI5','IL26','MB','NEIL3','GSTA4','PHEX','SMAD2','CENPF','ANK1','ADCY1','LAIR2','SNRPD1','MICAL2','DHFR','WDHD1','BIRC5','SLC39A14','HELLS','LIMA1','CDC25C','CDC7','GATA3']
cyc=['NEIL3','CENPF','DHFR','WDHD1','BIRC5','HELLS','CDC25C','CDC7']
non=[g for g in th2 if g not in cyc]
prol=['MKI67','TOP2A','CCNB1','BUB1','CDK1','AURKA','PLK1','MCM2','TYMS','RRM2','CCNA2','KIF2C','CDC20','UBE2C']
tcell=['CD3D','CD3E','CD2','CD8A','GZMA','PRF1']
print('missing th2',[g for g in th2 if g not in L.index],'missing prol',[g for g in prol if g not in L.index])
Z=L.sub(L.mean(1),axis=0).div(L.std(1)+1e-9,axis=0)
def sc(gs): gs=[g for g in gs if g in Z.index]; return Z.loc[gs].mean(0)
s=pd.DataFrame({'th2':sc(th2),'th2_cyc8':sc(cyc),'th2_non18':sc(non),'prolif':sc(prol),'tcell':sc(tcell)})
print('Spearman (IMmotion150 ccRCC, n=%d):'%len(s)); print(s.corr(method='spearman').round(2).to_string())
# Y / sex
yg=['RPS4Y1','DDX3Y','KDM5D','UTY','EIF1AY','ZFY','USP9Y']
ys=L.loc[[g for g in yg if g in L.index]].mean(0); xi=L.loc['XIST']
male=(ys>ys.median()-2)&(xi<xi.median())
from collections import Counter
print('Yscore pct', np.round(np.percentile(ys,[0,10,20,25,30,40,50,75,100]),2))
print('XIST pct', np.round(np.percentile(xi,[0,10,25,50,75,90,100]),2))
# 2-means on (ys, xi)
v=np.c_[ys.values, xi.values]
c=np.array([[ys.max(),xi.min()],[ys.min(),xi.max()]])
for _ in range(20):
    lab=((v[:,None,:]-c[None])**2).sum(2).argmin(1); c=np.array([v[lab==k].mean(0) for k in range(2)])
print('cluster centers (Y,XIST)',c.round(2),'sizes',np.bincount(lab))
ym=ys.values[lab==0]
print('Y score within expression-males: pct', np.round(np.percentile(ym,[1,5,10,25,50,75,95]),2),'SD',ym.std().round(2))
print('males with Y score >2 SD below male median:', int(np.sum(ym < np.median(ym)-2*np.std(ym))), ' >1.5 log2 units below median:', int(np.sum(ym<np.median(ym)-1.5)))
