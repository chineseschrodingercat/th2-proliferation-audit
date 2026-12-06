"""Cross-check retrieval, source identifiers and working extraction against stored originals."""
from pathlib import Path
import hashlib
import json
import re
import xml.etree.ElementTree as ET
import pandas as pd
from bs4 import BeautifulSoup
from round05_p0_search import ROOT, OUT, RAW

def main():
    evidence=pd.read_csv(OUT/'neighbor_extraction.tsv',sep='\t',dtype=str).fillna('')
    manifest=pd.read_csv(OUT/'fulltext_manifest.tsv',sep='\t',dtype=str).fillna('')
    records=pd.read_csv(OUT/'search_records.tsv.gz',sep='\t',dtype=str).fillna('')
    unique=pd.read_csv(OUT/'unique_records.tsv.gz',sep='\t',dtype=str).fillna('')
    logs=pd.read_csv(OUT/'search_log.tsv',sep='\t')
    assert manifest.study.is_unique and evidence.study.is_unique and unique.record_key.is_unique
    assert set(evidence.study)<=set(manifest.study)
    assert set(records.record_key)==set(unique.record_key)
    for row in logs.itertuples():
        hits=records[records.query_id==row.query_id]
        assert len(hits)==row.hits==row.retrieved
        at=RAW/row.query_id
        if row.resource=='PubMed':
            searched=json.loads((at/'esearch.json').read_bytes())['esearchresult']
            ids={a.findtext('./MedlineCitation/PMID') for f in at.glob('records_*.xml') for a in ET.parse(f).getroot().findall('./PubmedArticle')}
            assert set(searched['idlist'])==ids==set(hits.source_id)
        else:
            pages=[json.loads(p.read_bytes()) for p in at.glob('results_*.json')]
            raw=[r for p in pages for r in p['resultList']['result']]
            assert all(p['hitCount']==len(raw) for p in pages)
            assert {r.get('pmid') or r['id'] for r in raw}==set(hits.source_id)
    for row in manifest.itertuples():
        if not row.file:continue
        p=ROOT/row.file
        assert hashlib.sha256(p.read_bytes()).hexdigest()==row.sha256
        if p.suffix=='.xml':
            s=BeautifulSoup(p.read_bytes(),'xml')
            assert s.find('article-meta').find('article-id',attrs={'pub-id-type':'doi'}).get_text(strip=True).lower()==row.doi.lower()
            assert s.find('body') is not None
    by_doi=dict(zip(manifest.doi.str.lower(),manifest.study))
    mapped=unique[['source_id','doi','record_key','title','query_ids']].copy()
    mapped['source_review_id']=mapped.doi.str.lower().map(by_doi).fillna('')
    mapped['status']=mapped.source_review_id.map(lambda k:'selected for source inspection' if k else 'retrieved; outside selected detailed evidence set')
    mapped.to_csv(OUT/'retrieval_disposition.tsv.gz',index=False,sep='\t',compression={'method':'gzip','mtime':0})
    index=evidence.merge(manifest[['study','doi','pmid','title','status','file']],on='study',validate='one_to_one')
    index['primary_link']='https://doi.org/'+index.doi
    index['retrieval']=''
    members=set(unique.doi.str.lower())
    index['retrieval']=['database search; also independently looked up' if d.lower() in members else 'named lookup, related citation, or independent targeted lookup' for d in index.doi]
    index.to_csv(OUT/'neighbor_evidence_with_sources.tsv',index=False,sep='\t')
    summary=dict(search_date='2026-12-05',queries=len(logs),occurrences=len(records),distinct_reports=len(unique),
                 occurrences_by_resource={k:int(n) for k,n in logs.groupby('resource').hits.sum().items()},
                 commented_studies=len(evidence),source_records=len(manifest),source_records_with_local_fulltext=int(manifest.status.str.contains('full text').sum()-(manifest.status=='server metadata; corresponding peer-reviewed full text archived').sum()),
                 detailed_sources_in_database_search=int(mapped.source_review_id.ne('').sum()),
                 verification='Original response ID sets, record counts, deduplication keys, every available full-text checksum and XML article DOI verified independently.')
    (OUT/'verification.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(summary,ensure_ascii=False))
if __name__=='__main__':main()
