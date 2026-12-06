import pandas as pd, numpy as np, sys, warnings
warnings.filterwarnings('ignore')
from lifelines import CoxPHFitter
d=sys.argv[1]
X=pd.read_csv(f'{d}/data_mrna_seq_tpm.txt',sep='\t',index_col=0); X=X[~X.index.duplicated()].astype(float)
L=np.log2(X+1); Z=L.sub(L.mean(1),axis=0).div(L.std(1)+1e-9,axis=0)
th2=['PMCH','AHI1','PTGIS','CXCR6','EVI5','IL26','MB','NEIL3','GSTA4','PHEX','SMAD2','CENPF','ANK1','ADCY1','LAIR2','SNRPD1','MICAL2','DHFR','WDHD1','BIRC5','SLC39A14','HELLS','LIMA1','CDC25C','CDC7','GATA3']
cyc=['NEIL3','CENPF','DHFR','WDHD1','BIRC5','HELLS','CDC25C','CDC7']; non=[g for g in th2 if g not in cyc]
prol=['MKI67','TOP2A','CCNB1','BUB1','CDK1','AURKA','PLK1','MCM2','TYMS','RRM2','CCNA2','KIF2C','CDC20','UBE2C']
sc=lambda gs: Z.loc[gs].mean(0)
S=pd.DataFrame({'th2':sc(th2),'th2_non18':sc(non),'th2_cyc8':sc(cyc),'prolif':sc(prol)})
S=(S-S.mean())/S.std()
cp=pd.read_csv(f'{d}/data_clinical_patient.txt',sep='\t',comment='#').set_index('PATIENT_ID')
cs=pd.read_csv(f'{d}/data_clinical_sample.txt',sep='\t',comment='#').set_index('SAMPLE_ID')
df=S.join(cp[['PFS_STATUS','PFS_MONTHS','ICI_RX']]).join(cs[['NON_ICI_RX']])
df['event']=df.PFS_STATUS.astype(str).str.startswith('1').astype(int)
df['arm']=np.where(df.ICI_RX.notna()&(df.ICI_RX.astype(str)!='nan'), df.ICI_RX.astype(str), df.NON_ICI_RX.astype(str))
print(df.arm.value_counts().to_dict(), 'events', df.event.sum())
df=df.dropna(subset=['PFS_MONTHS'])
df['armc']=df.arm.astype('category').cat.codes
for v in ['th2','th2_non18','th2_cyc8','prolif']:
    c=CoxPHFitter().fit(df[[v,'PFS_MONTHS','event','armc']],'PFS_MONTHS','event',strata=['armc'])
    print(f'{v:10s} HR/SD {np.exp(c.params_[v]):.2f} ({np.exp(c.confidence_intervals_.loc[v]).round(2).tolist()}) p={c.summary.loc[v,"p"]:.3g}')
c=CoxPHFitter().fit(df[['th2','prolif','PFS_MONTHS','event','armc']],'PFS_MONTHS','event',strata=['armc'])
print('th2 adj prolif HR', np.exp(c.params_).round(2).to_dict(), 'p', c.summary.p.round(3).to_dict())
sun=df[df.arm.str.contains('unitinib',case=False)]
for v in ['th2','th2_non18','th2_cyc8']:
    c=CoxPHFitter().fit(sun[[v,'PFS_MONTHS','event']],'PFS_MONTHS','event')
    print(f'sunitinib arm only n={len(sun)} {v}: HR/SD {np.exp(c.params_[v]):.2f} p={c.summary.loc[v,"p"]:.3g}')
