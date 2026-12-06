"""Recreate support provenance snapshots after r06_c7_sources.py, before running r06_c7_blind.py."""
import json
from pathlib import Path
from r06_c7_sources import D,EUTIL,fetch,geo_sources
def main():
    (D/'GEO').mkdir(exist_ok=True,parents=True)
    papers=sorted({str(p) for item in geo_sources().values() if 'Homo sapiens' in item.get('taxon','') for p in item.get('pubmedids',[])})
    for i in range(0,len(papers),70):
        fetch(EUTIL+'efetch.fcgi',D/'GEO'/f'Human_publications_{i}.xml',
              dict(db='pubmed',retmode='xml',id=','.join(papers[i:i+70])))
    s3='https://pmc-oa-opendata.s3.amazonaws.com/'
    for rel,name in [('PMC3849585.1/1471-2164-14-632-S1.xlsx','HPCA_S1.xlsx'),
                     ('PMC2676112.1/PMC2676112.1.xml','GEO/GSE13887_paper.xml'),
                     ('PMC3849585.1/PMC3849585.1.xml','HPCA_article.xml'),
                     ('PMC5330663.1/PMC5330663.1.xml','Godec2016.xml'),
                     ('PMC5688663.1/13059_2017_1349_MOESM1_ESM.xlsx','xCell2017_source_samples.xlsx')]:
        fetch(s3+rel,D/name)
if __name__=='__main__':main()
