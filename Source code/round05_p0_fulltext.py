"""Retrieve source versions used to adjudicate overlap; retain original bytes and hashes."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
import re
import time
import requests
import pandas as pd
from bs4 import BeautifulSoup
import pymupdf
from round05_p0_search import ROOT,OUT,RAW,EUTIL,request
LIT=ROOT/"Literature/round05/fulltext"
CAT={
 "Danaher2017":"10.1186/s40425-017-0215-8",
 "Sturm2019":"10.1093/bioinformatics/btz363",
 "AvilaCobos2020":"10.1038/s41467-020-19015-1",
 "Schelker2017":"10.1038/s41467-017-02289-3",
 "Racle2017":"10.7554/eLife.26476",
 "Aybey2023":"10.3389/fimmu.2023.1194745",
 "Tu2025":"10.1016/j.xcrm.2025.102450",
 "Alay2021":"10.1136/jitc-2020-001601",
 "ConsensusTME2019":"10.1158/0008-5472.CAN-18-3560",
 "OvarianIF2020":"10.1038/s41588-020-0630-5",
 "Kreis2024":"10.1158/2767-9764.CRC-23-0383",
 "DREAM2024":"10.1038/s41467-024-50618-0",
 "RealBulk2026":"10.1186/s13059-026-03942-1",
 "xCell2017":"10.1186/s13059-017-1349-1",
 "xCell2_2025":"10.1186/s13059-025-03784-3",
 "PanCancer2025":"10.1038/s41598-025-09075-y",
 "Pitfalls":"10.1093/noajnl/vdaf047",
 "scBeacon2024":"10.1016/j.crmeth.2024.100799",
 "Charoentong2017":"10.1016/j.celrep.2016.12.019",
 "Thorsson2018":"10.1016/j.immuni.2018.03.023",
 "Omnideconv2026":"10.1186/s13059-026-03955-w",
 "ConfoundR2022":"10.1158/1078-0432.CCR-22-1102",
 "ImSig2018":"10.1158/2326-6066.CIR-18-0342",
 "CD4activation2022":"10.1038/s41588-022-01066-3",
 "Szabo2019":"10.1038/s41467-019-12464-3",
 "Hu2024":"10.1186/s13059-024-03292-w",
 "Nadel2021":"10.1093/bib/bbab265",
}
def get(u):
    last=None
    for attempt in range(2):
        try:
            r=requests.get(u,timeout=(10,24));r.raise_for_status();return r.content
        except Exception as e:last=e
    raise last
def prepare_records():
    root=RAW/"known_and_snowball_v3"
    root.mkdir(parents=True,exist_ok=True)
    q=" OR ".join((('"'+key+'"[aid]') if key.startswith("10.") else ('"'+key+'"[title]')) for key in CAT.values())
    j=request(EUTIL+"esearch.fcgi",dict(db="pubmed",term=q,retmode="json",retmax=200),root/"ids.json")
    ids=j['esearchresult']['idlist']
    b=request(EUTIL+"efetch.fcgi",dict(db='pubmed',id=','.join(ids),retmode='xml'),root/'reports.xml','xml')
    records=[]
    for a in BeautifulSoup(b,'xml').find_all('PubmedArticle'):
        art=a.find('Article')
        idmap={i.get('IdType'):i.text for i in a.find('PubmedData').find('ArticleIdList',recursive=False).find_all('ArticleId',recursive=False)}
        title=art.ArticleTitle.get_text(' ',strip=True)
        rec=dict(doi=idmap.get('doi',''),pmid=idmap['pubmed'],pmcid=idmap.get('pmc',''),title=title,
                 authors=', '.join(x.LastName.text for x in art.find_all('Author') if x.LastName),
                 published=art.find('Journal').JournalIssue.PubDate.get_text('-',strip=True))
        for name,key in CAT.items():
            if rec['doi'].casefold()==key.casefold() or re.sub(r'[^a-z0-9]','',title.lower())==re.sub(r'[^a-z0-9]','',key.lower()):
                records.append(dict(study=name,**rec));break
    return records
def one(r):
    key=r['study'];pmc=r['pmcid'];u='';status='metadata only';path='';localhash=''
    try:
        if key=='Nadel2021':
            u=f'https://pmc.ncbi.nlm.nih.gov/articles/{pmc}/'
            path=LIT/(key+'.html')
            if not path.exists():
                b=get(u);h=BeautifulSoup(b,'html.parser')
                assert r['doi'].lower() in h.get_text(' ',strip=True).lower() and h.find('article') and len(h.find('article').get_text())>16000
                path.write_bytes(b)
            status='full text PMC HTML'
        elif pmc:
            u=f'https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/{pmc}.1.xml'
            path=LIT/(key+'.xml')
            def matches(raw):
                paper=BeautifulSoup(raw,'xml')
                node=paper.find('article-meta').find('article-id',attrs={'pub-id-type':'doi'})
                return paper.find('body') is not None and node is not None and node.get_text(strip=True).casefold()==r['doi'].casefold()
            if not path.exists() or not matches(path.read_bytes()):
                try:raw=get(u)
                except Exception:
                    u=f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML';raw=get(u)
                assert matches(raw),f"DOI mismatch in {u}"
                path.write_bytes(raw)
            assert matches(path.read_bytes())
            status='full text XML'
        elif key in ('ConsensusTME2019','ImSig2018'):
            u={'ConsensusTME2019':'https://api.repository.cam.ac.uk/server/api/core/bitstreams/4dee38d4-1002-41d1-9b05-bd3f1f203c28/content','ImSig2018':'https://www.pure.ed.ac.uk/ws/portalfiles/portal/74748346/Immune_cell_gene_signatures_for_profiling_the_microenvironment_of_solid_tumours.pdf'}[key]
            path=LIT/(key+'.pdf')
            if not path.exists():
                b=get(u);assert b.startswith(b'%PDF');path.write_bytes(b)
            with pymupdf.open(path) as d:assert d.page_count>10
            status='author accepted full text PDF'
        if path:localhash=hashlib.sha256(path.read_bytes()).hexdigest()
    except Exception as e:status='retrieval incomplete: '+str(e)[:95];path=''
    print(key,status,flush=True)
    return dict(**r,status=status,source_url=u,file=path.relative_to(ROOT).as_posix() if path else '',sha256=localhash)
def main():
    LIT.mkdir(exist_ok=True,parents=True);OUT.mkdir(exist_ok=True,parents=True)
    records=prepare_records()
    with ThreadPoolExecutor(6) as ex:out=list(ex.map(one,records))
    for study,server,doi,link in [('Alay2020preprint','medrxiv','10.1101/2020.08.14.20174789','Alay2021'),('ConfoundR2022preprint','biorxiv','10.1101/2022.04.15.488354','ConfoundR2022')]:
        api=f'https://api.biorxiv.org/details/{server}/{doi}'
        snapshot=RAW/(study+'_metadata.json')
        if not snapshot.exists():snapshot.write_bytes(get(api))
        item=json.loads(snapshot.read_bytes())['collection'][-1]
        path=LIT/(study+'.xml')
        if study=='Alay2020preprint' and not path.exists():
            b=get(item['jatsxml'])
            assert BeautifulSoup(b,'xml').find('article-id',attrs={'pub-id-type':'doi'}).text.casefold()==doi.casefold()
            path.write_bytes(b)
        source=path if path.exists() else snapshot
        out.append(dict(study=study,doi=doi,pmid='',pmcid='',title=item['title'],authors=item['authors'],published=item['date'],status='original preprint full text XML' if path.exists() else 'server metadata; corresponding peer-reviewed full text archived',source_url=item['jatsxml'] if path.exists() else api,file=source.relative_to(ROOT).as_posix(),sha256=hashlib.sha256(source.read_bytes()).hexdigest()))
    pd.DataFrame(out).to_csv(OUT/'fulltext_manifest.tsv',sep='\t',index=False)
    print('unresolved',[k for k in CAT if k not in {x['study'] for x in out}])
if __name__=='__main__':main()

