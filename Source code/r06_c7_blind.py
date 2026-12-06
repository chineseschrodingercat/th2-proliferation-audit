"""Build the R06 C7 directional sensitivity panel using reference-source information only."""
from collections import Counter,defaultdict
from pathlib import Path
import hashlib,json,re
import pandas as pd
from bs4 import BeautifulSoup
from definitions import GeneMap,NONIMMUNE
from r06_c7_sources import ROOT,D,O,geo_sources

FMT='C7_ImmuneSigDB'
def hashfile(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def digest(m):
    return hashlib.sha256('\n'.join(sorted(set(m))).encode()).hexdigest()
def groups():
    """Each row is one curated comparison, with original A and B Geo Sample_title selectors."""
    out={}
    def add(g,k,line,a,b,note,left='resting',right='activated'):
        pid=g+'_'+k
        assert pid not in out
        out[pid]=(line,a,b,left,right,note)
    for level in ['HIGH','LOW']:
        add('GSE12198','CTRL_VS_'+level+'_IL2_STIM_NK_CELL','NK','^Primary human NK cell',f'^NK cell stimulated by {level} dose IL2','Primary NK cells compared with defined cytokine activation in the same study and lineage.')
    add('GSE12198','NK_VS_NK_ACT_EXPANSION_SYSTEM_DERIVED_NK_CELL','NK','^Primary human NK cell','^NKAES-derived NK cell','Fresh peripheral NK cells versus cells expanded in the study activation/expansion system.')
    add('GSE22919','RESTING_VS_IL2_IL12_IL15_STIM_NK_CELL','NK','^unstimulated_freshly_isolated','^stimulated_24hr','GEO and the paper identify IL-2, IL-12 and IL-18; MSigDB names IL-15. The source has exactly two arms: freshly isolated and cytokine stimulated. Exposure state and direction are identifiable.')
    for time in ['0.5','1','2','4','6','12','24','48','72']:
        t=re.escape(time)
        add('GSE17974',f'0H_VS_{time}H_IN_VITRO_ACT_CD4_TCELL','CD4 T','_0h_rep',f'_Act_{t}h_rep','Source states untreated naive cord CD4 cells sampled at time zero; the no-added-polarizing-cytokine arm still received T-cell activation. Broad brief uses untreated for this latter condition.')
        add('GSE17974',f'CTRL_VS_ACT_IL4_AND_ANTI_IL12_{time}H_CD4_TCELL','CD4 T','_0h_rep',f'_Act\\+IL-4_{t}h_rep','Same time-zero untreated baseline versus T-cell activation with polarizing cytokine. Replicates and time points are correlated within this GEO study.')
    for age in ['OLD','YOUNG']:
        for t in ['16','40','72']:
            add('GSE36476',f'CTRL_VS_TSST_ACT_{t}H_MEMORY_CD4_TCELL_{age}','CD4 memory T',f'_0_hour_{age}-',f'_{t}_hour_{age}-','Sorted human memory CD4 T cells from the same age stratum sampled before and following activation; participants and time points retained in a single source cluster.')
    for t in ['3','6','12','24']:
        add('GSE8921',f'UNSTIM_0H_VS_TLR1_2_STIM_MONOCYTE_{t}H','monocyte',r'\b0h Media$',rf'\b{t}h TLR2/1L$','Primary peripheral blood monocytes sampled at time zero and following a defined TLR2/1 agonist; time-matched medium-control comparisons were separately excluded.')
    add('GSE32901','NAIVE_VS_TH1_CD4_TCELL','CD4 T','^Na.ve_Donor','^Th1_Donor','Original paper and GEO identify peripheral sorted naive CD4 cells and in vitro activated/differentiated Th1 cells derived from naive CD4. Other expanded arms began from a memory subset.')
    for state in ['CLASSICAL_M1','ALTERNATIVE_M2']:
        add('GSE5099','MONOCYTE_VS_'+state+'_MACROPHAGE','monocyte/macrophage','^Monocyte at T0','^classical or M1 activated' if state=='CLASSICAL_M1' else '^alternative or M2 activated','Fresh peripheral monocytes versus their in vitro polarized macrophage lineage. Maturation accompanies the explicit activation; technical platforms share a source cluster.')
    for left,ls in [('DOUBLE_NEGATIVE','^DoubleNegative'),('DOUBLE_POSITIVE','^DoublePositive'),('IMMATURE_CD4_SINGLE_POSITIVE','^ImmatureSinglePositive')]:
        for cd in ['4','8']:
            add('GSE22601',f'{left}_VS_CD{cd}_SINGLE_POSITIVE_THYMOCYTE','thymic T',ls,rf'^SinglePositive{cd}\+','Sorted human intrathymic T-cell developmental precursor compared with the lineage single-positive endpoint; the comparison concerns development. Source-compatible GSMs shown; technical RNA amplification is annotated in the original titles.',left='progenitor',right='resting')
    add('GSE26156','DOUBLE_POSITIVE_VS_CD4_SINGLE_POSITIVE_THYMOCYTE','thymic T','^DP_','^SP_','Flow-sorted double-positive thymic precursors versus CD4 single-positive cells from human thymus; specimens were pooled within biological replicates.',left='progenitor',right='resting')
    return out

STUDY_REASONS={
'GSE13738':'Nominal resting cells were recovered after stimulated co-culture and selected for lack of CD25 induction.',
'GSE13887':'GEO profiles untouched total CD3 T cells. C7 specifies CD4 and a definitive immediate-harvest resting arm cannot be traced for this subset.',
'GSE15139':'Exposure provenance conflicts: all six sample titles assign the opposite group to source_name and characteristics. No source-backed repair of the curated contrast.',
'GSE15659':'Activated and resting Tregs are ex vivo phenotypes, without a paired in vitro activation manipulation.',
'GSE14908':'Resting control is a 24-hour unstimulated culture.',
'GSE17301':'Unstimulated control was cultured in medium; time-zero ex vivo samples are absent.',
'GSE18893':'Both media controls and cytokine arms were cultured for 2 or 24 hours.',
'GSE34156':'C7 descriptions compare untreated and activated monocytes at matched 6 or 24 hours. GEO additionally has time zero but no corresponding C7 comparison.',
'GSE3720':'Expanded cells received PBS or stimulus; PBS treatment does not restore an ex vivo resting reference.',
'GSE2706':'Dendritic cells were generated or maintained in vitro before the stimulus comparison.',
'GSE14000':'The unstimulated reference is a monocyte-derived dendritic-cell culture.',
'GSE16385':'GEO distinguishes time-zero monocytes from matched untreated macrophage cultures. C7 labels for the contrasts do not establish a fresh baseline and matched starting cells.',
'GSE1925':'Baseline macrophages were obtained after M-CSF culture.',
'GSE1740':'Assay compares previously cultured/primed cells.',
'GSE16386':'Both macrophage arms were stimulated.',
'GSE19888':'Study used HMC-1 mast-cell line.',
'GSE20198':'Baseline is an activated CD4 culture.',
'GSE26351':'Both arms were selected as CD34+ progenitors.',
'GSE35685':'All selected groups are CD34+ hematopoietic or lymphoid-primed progenitors.',
'GSE4590':'All four sorted developmental stages were precursor B cells.',
'GSE17186':'Fresh transitional B phenotypes are mature-lineage transitional stages; cells were not selected as hematopoietic progenitors or cycling cells.',
'GSE12845':'B-cell compartment or anatomical germinal-center zone was selected, without explicit selection for progenitor identity or cycling.',
'GSE38697':'Germinal-center zone surface phenotype was selected. Both zones can contain cycling cells.',
'GSE15271':'CXCR4-defined germinal-center phenotypes did not establish progenitor or cycling selection.',
'GSE23321':'Stem-cell-like memory is an antigen-experienced T-cell subset, without progenitor selection or in vitro activation in the contrast.',
'GSE2405':'Contrasts quantify organism exposure over time. Acute infection itself does not identify a defined in vitro immune activation/expansion state.',
'GSE37416':'Contrasts explicitly classify cells by bacterial exposure and time, without a separately identified activation phenotype.',
'GSE19772':'Study contrasts infection or inhibitor conditions rather than explicitly selected activation/expansion states.',
'GSE5099':'M-CSF maturation alone does not isolate activation; the alternative/classical polarization vs fresh monocyte contrasts are assessed separately.',
'GSE8921':'Unstimulated arms lacking the time-zero label include time-matched cultured media controls; other comparisons are among stimulated samples.',
'GSE17974':'Comparison is between activated time points or cytokine conditions, rather than including the untreated time-zero group.',
'GSE36476':'Both arms compare donor ages at a shared state; source state contrast absent.',
'GSE32901':'The other expanded CD4 subtypes originated from sorted memory populations, or both arms were expanded; naive-versus-memory origin is confounded.',
'GSE22601':'Both arms are precursors or neither arm is a documented precursor versus mature same-lineage endpoint.',
'GSE12198':'Both compared NK groups underwent in vitro stimulation.',
}
def sources_of_discovery():
    char=pd.read_excel(ROOT/'Literature/Charoentong2017/mmc2.xlsx',header=None).fillna('')
    hpca=pd.read_excel(D/'HPCA_S1.xlsx').fillna('')
    flags=defaultdict(set);gsms=defaultdict(set);series_to_samples=defaultdict(set)
    def feed(series,sample,why):
        for g in re.findall(r'GSE\d+',str(series)):
            flags[g].add(why)
            for m in re.findall(r'GSM\d+',str(sample)):
                gsms[m].add(why);series_to_samples[g].add(m)
    for r in char.itertuples(index=False,name=None):feed(r[1],r[2],'Charoentong Table S5')
    for _,r in hpca.iterrows():feed(r['Series'],r['Chip ID'],'xCell HPCA source atlas, Mabbott Table S1 (conservative upper bound)')
    for g,why in [('GSE22886','xCell IRIS'),('GSE24759','xCell Novershtern'),('GSE49910','xCell HPCA'),('GSE1323','Bindea supplement'),('GSE6740','Bindea supplement'),('GSE3982','Bindea supplement Garvan cells, Garvan GSE3982 study')]:flags[g].add(why)
    return flags,gsms,series_to_samples
def study_exclude(k,n,source,brief):
    reason=STUDY_REASONS.get(k)
    if reason:return reason
    if re.search('PBMC|WHOLE_BLOOD|LEUKOCYTE|EPITHELIAL|FIBROBLAST|ENDOTHEL|NEURON|SMOOTH_MUSCLE|HEK293|CELL_LINE',n):
        return 'Mixed, nonimmune or cell-line material; no traceable matched primary immune lineage.'
    if re.search('INFECT|_INF_|HEALTHY_VS|PATIENT|VACCIN|IN_VIVO|_WT_|MUTANT|_KO_',n):
        return 'Clinical status, in vivo exposure, infection or genotype; requested ex vivo resting/activated or developmental comparator not established.'
    if re.search('STIM|UNTREAT|ACTIV|TREATED|_ACT_|CTRL|MATURE|PROGEN|_PRE_|EXPAND',n):
        return 'Study/sample metadata and curator description do not establish both a matched lineage and the required fresh-resting vs activation/precursor contrast.'
    return 'Surface phenotype, lineage, anatomical source or other condition comparison, without a verified exposure-matched pair.'
def main():
    O.mkdir(exist_ok=True,parents=True)
    meta=json.loads((O/'c7_release_metadata.json').read_bytes())
    gmt=ROOT/'Data/raw/R05/reference_access/C7_ImmuneSigDB.gmt'
    gs={r[0]:r[2:] for line in gmt.read_text(encoding='utf-8').splitlines() if (r:=line.split('\t'))}
    assert set(gs)==set(meta)
    gm=GeneMap()
    members=pd.read_csv(ROOT/'Data/derived/definitions/source_membership.tsv',sep='\t',keep_default_na=False)
    m=members[(members.source.eq('Bindea_S1')&~members['set'].isin(NONIMMUNE))|members.source.isin(['Charoentong_S6','PanImmune'])]
    disc={f+'|'+n:set(g.approved)-{''} for (f,n),g in m.groupby(['source','set'])}
    xx=pd.read_csv(ROOT/'Data/derived/round04/xCell_author_members.tsv',sep='\t')
    for n,g in xx.groupby('id'):disc['xCell|'+n]={gm.resolve(x)[0] for x in g.gene}-{''}
    assert len(disc)==650
    exact=defaultdict(list)
    for n,g in disc.items():exact[digest(g)].append(n)
    recipe=groups();assert all(n+'_UP' in meta for n in recipe),set(n for n in recipe if n+'_UP' not in meta)
    src=geo_sources();discovery,dis_gsm,source_gsms=sources_of_discovery();pairs=[];rows=[];sets={};seen={}
    norm={g:gm.resolve(g)[0] for g in {s for z in gs.values() for s in z}}
    down_source={v['EXACT_SOURCE'].rsplit('_',1)[0]:k for k,v in meta.items() if k.endswith('_DN')}
    linked_dn=set()
    for u in sorted(i for i in gs if i.endswith('_UP')):
        n=u[:-3];g=n.split('_')[0];a=meta[u];dn=n+'_DN'
        if dn not in meta:dn=down_source[a['EXACT_SOURCE'].rsplit('_',1)[0]]
        assert dn not in linked_dn
        linked_dn.add(dn);b=meta[dn];geo=src.get(g,{});tax=geo.get('taxon','Mus musculus' if g in ['KAECH','GOLDRATH'] else 'unknown')
        exacthits=set()
        for item in [u,dn]:exacthits.update(exact[digest({norm[s] for s in gs[item]}-{''})])
        tag={};reason='';status='';raw=tuple();sourcefiles=[]
        cohort_overlap=set(z['accession'] for z in geo.get('samples',[]))&set(dis_gsm)
        common=dict(comparison=n,study=g,source_species=tax,pmid=a['PMID'],geo_url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+g if g.startswith('GSE') else '',geo_study_title=geo.get('title',''),curated_description_UP=a['DESCRIPTION_BRIEF'],curated_description_DN=b['DESCRIPTION_BRIEF'],up_source=a['EXACT_SOURCE'],dn_source=b['EXACT_SOURCE'],discovery_matches='|'.join(sorted(discovery.get(g,set()))),geo_study_gsm_overlap='|'.join(sorted(cohort_overlap)),discovery_exact_set='|'.join(sorted(exacthits)))
        if tax!='Homo sapiens':status='exclude_source_species';reason='Primary experiment was mouse or mixed-species/cell-line; 2025.1.Hs symbols alone do not identify a human source.'
        elif exacthits:status='exclude_identical_discovery';reason='An approved-symbol membership fingerprint matches a discovery signature.'
        elif g in discovery or cohort_overlap:
            status='exclude_shared_or_unresolved_source';reason='Original study or GSM identifiers overlap a discovery source; independence from the archived derivation experiment cannot be established. Study-level overlap is distinguished from identified GSM overlap.'
        elif n not in recipe:
            status='exclude_no_verified_state_contrast';reason=study_exclude(g,n,geo,a['DESCRIPTION_BRIEF'])
        else:
            line,patA,patB,left,right,note=recipe[n]
            fs=sorted((D/'GEO').glob(g+'*.json'));sourcefiles=[f.name for f in fs]
            allrows={r['geo_accession']:r for f in fs if f.name==g+'.json' or f.name.startswith(g+'-GPL') for r in json.loads(f.read_bytes())['samples']}
            sa=sorted(i for i,r in allrows.items() if re.search(patA,r['title'],re.I))
            sb=sorted(i for i,r in allrows.items() if re.search(patB,r['title'],re.I))
            assert sa and sb and not set(sa)&set(sb),(n,patA,patB,sa,sb)
            assert not (set(sa)|set(sb))&set(dis_gsm)
            pair_fingerprint=(g,tuple(sa),tuple(sb))
            if pair_fingerprint in seen:status='exclude_comparison_alias';reason=seen[pair_fingerprint]
            else:
                seen[pair_fingerprint]=n;status='include_sensitivity';reason=note
                raw=(sa,sb);secondary='progenitor' in {left,right}
                for sig,expo,samples,arm in [(u,left,sa,'A'),(dn,right,sb,'B')]:
                    rows.append(dict(signature=sig,family=FMT,lineage=line,exposure=expo,pair_id='' if secondary else n,cluster=g,primary=False,secondary_pair_id=n if secondary else '',comparison=n,source_arm=arm,source_compatible_GSM='|'.join(samples),pmid=a['PMID'],geo=g,source_note=note))
                    sets[sig]=gs[sig]
        common.update(status=status,reason=reason,arm_A_GSM='|'.join(raw[0]) if raw else '',arm_B_GSM='|'.join(raw[1]) if raw else '',source_metadata='|'.join(sourcefiles));pairs.append(common)
    df=pd.DataFrame(rows);aud=pd.DataFrame(pairs)
    assert len(aud)==2436 and len(gs)==4872 and df.signature.is_unique and set(df.signature)==set(sets)
    for col,exposures in [('pair_id',{'activated','resting'}),('secondary_pair_id',{'progenitor','resting'})]:
        for pair,sub in df[df[col]!=''].groupby(col):
            assert len(sub)==2 and set(sub.exposure)==exposures and sub.cluster.nunique()==1
    df.to_csv(O/'c7_metadata.tsv',sep='\t',index=False,lineterminator='\n')
    (O/'c7_sets.json').write_text(json.dumps(sets,ensure_ascii=False,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    aud.to_csv(O/'c7_comparison_screen.tsv',sep='\t',index=False,lineterminator='\n')
    pd.DataFrame([{'original_study':s,'discovery_evidence':'|'.join(sorted(v)),'sample_accessions':'|'.join(sorted(source_gsms[s]))} for s,v in sorted(discovery.items())]).to_csv(O/'c7_discovery_sources.tsv',sep='\t',index=False,lineterminator='\n')
    summary={'endpoint_blind':True,'discovery_set_count':len(disc),'gmt_sets':len(gs),'original_comparisons':len(aud),'species':dict(Counter(aud.source_species)),'decisions':dict(Counter(aud.status)),'accepted_sets':len(df),'activated_resting_pairs':df.pair_id.replace('',pd.NA).nunique(),'activated_resting_study_clusters':df[df.pair_id!=''].cluster.nunique(),'progenitor_resting_pairs':df.secondary_pair_id.replace('',pd.NA).nunique(),'progenitor_resting_study_clusters':df[df.secondary_pair_id!=''].cluster.nunique(),'inputs_and_outputs':{}}
    for p in [gmt,D/'msigdb_v2025.1.Hs.xml.zip',D/'HPCA_S1.xlsx',ROOT/'Literature/Charoentong2017/mmc2.xlsx',ROOT/'Literature/Bindea2013/mmc1.pdf',ROOT/'Literature/Thorsson2018/PanImmune_GeneSet_Definitions.xlsx',Path(__file__),Path(__file__).with_name('r06_c7_sources.py'),O/'c7_sets.json',O/'c7_metadata.tsv',O/'c7_comparison_screen.tsv',O/'c7_discovery_sources.tsv',*sorted((D/'GEO').glob('*'))]:
        if p.is_file():summary['inputs_and_outputs'][p.relative_to(ROOT).as_posix()]=hashfile(p)
    (O/'c7_lock.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print({k:v for k,v in summary.items() if k!='inputs_and_outputs'})
if __name__=='__main__':main()
