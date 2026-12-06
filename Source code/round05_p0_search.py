"""Date-bounded searches. Cached original responses permit offline verification and replay."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse
import json
import re
import time
import hashlib
from datetime import datetime,timezone
import requests
import pandas as pd
from bs4 import BeautifulSoup

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"Results/round05/P0"
RAW=ROOT/"Literature/round05/search_snapshots"
EPMC="https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EUTIL="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
START="2015-01-01"
END="2026-12-05"
DATE=f"FIRST_PDATE:[{START} TO {END}]"
PMDATE='("2015/01/01"[dp] : "2026/12/05"[dp])'
tum='(tumor*[tiab] OR tumour*[tiab] OR cancer*[tiab] OR carcinoma*[tiab])'
sc='("single-cell"[tiab] OR "single cell"[tiab] OR scRNA-seq[tiab] OR pseudobulk[tiab] OR "pseudo-bulk"[tiab])'
pm={
  "PM_benchmark":f'(deconvolution[ti] OR immunophenotyping[ti] OR "cell type quantification"[ti] OR "cell-type quantification"[ti]) AND (benchmark*[tiab] OR compar*[ti] OR evaluat*[ti] OR validat*[ti]) AND {sc} AND {tum}',
  "PM_signature":f'(signature*[ti] OR marker*[ti]) AND ("immune cell"[tiab] OR immunophenotyping[tiab] OR "immune infiltration"[tiab] OR "cell type"[ti] OR "cell-type"[ti]) AND {sc} AND {tum} AND (specificity[tiab] OR benchmark*[tiab] OR deconvolution[tiab] OR classification[tiab])',
  "PM_attribution":f'(signature*[ti] OR deconvolution[ti]) AND ("cellular origin"[tiab] OR "cell of origin"[tiab] OR "cell-type specificity"[tiab] OR spillover[tiab] OR "background prediction"[tiab]) AND {tum}',
  "PM_proliferation":f'(Th2[tiab] OR "T helper 2"[tiab] OR "activated T cells"[tiab] OR "activated CD4"[tiab]) AND (proliferation[tiab] OR "cell cycle"[tiab]) AND (signature*[tiab] OR gene-set[tiab]) AND {tum} AND (deconvolution[tiab] OR infiltration[tiab] OR immunophenotyp*[tiab])',
  "PM_stimulation":'("in vitro"[tiab] OR stimulated[tiab] OR stimulation[tiab]) AND ("T cell activation"[tiab] OR "activated T cells"[tiab] OR "CD4+ T cells"[tiab]) AND ("cell cycle"[tiab] OR proliferation[tiab]) AND (signature*[ti] OR activation[ti]) AND (transcriptom*[tiab] OR "RNA-seq"[tiab] OR "single-cell"[tiab])',
  "PM_Tu_identity":'Tu[1au] AND (deconvolution[tiab] OR immunophenotyping[tiab] OR "immune signatures"[tiab] OR "immune cell signatures"[tiab] OR "tumor microenvironment"[ti]) AND ("2024/01/01"[dp] : "2026/12/05"[dp])'
}
FTfam='(BODY:Bindea OR BODY:Charoentong OR BODY:PanImmune OR BODY:xCell OR BODY:ConsensusTME)'
FTsc='(TITLE_ABS:"single-cell" OR TITLE_ABS:"single cell" OR TITLE_ABS:scRNA* OR TITLE_ABS:pseudobulk OR TITLE_ABS:"pseudo-bulk")'
FTc='(TITLE_ABS:tumor* OR TITLE_ABS:tumour* OR TITLE_ABS:cancer* OR TITLE_ABS:carcinoma*)'
ep={
 "EP_named_family":f'{FTfam} AND {FTsc} AND {FTc} AND (TITLE:deconvolution OR TITLE:benchmark* OR TITLE:"immune cell" OR TITLE:"cell type" OR TITLE:"cell-type") AND (TITLE_ABS:specificity OR TITLE_ABS:benchmark* OR TITLE_ABS:validation OR TITLE_ABS:performance OR TITLE_ABS:comparison)',
 "EP_attribution":f'(BODY:Bindea OR BODY:Charoentong OR BODY:PanImmune) AND {FTc} AND (BODY:"cell of origin" OR BODY:"cellular origin" OR BODY:"cell type specificity" OR BODY:"cell-type specificity" OR BODY:spillover) AND (TITLE:"immune cell" OR TITLE:"gene signatures" OR TITLE:deconvolution)',
 "EP_proliferation":f'(BODY:Bindea OR BODY:Charoentong) AND BODY:Th2 AND {FTc} AND (TITLE_ABS:proliferation OR TITLE_ABS:"cell cycle") AND (TITLE_ABS:Th2 OR TITLE_ABS:"T helper 2")',
 "EP_reference_activation":f'{FTfam} AND BODY:"in vitro" AND (BODY:proliferation OR BODY:"cell cycle") AND (TITLE:"immune cell" OR TITLE:immunophenotyping) AND (TITLE:signature* OR TITLE:marker*)',
 "EP_signature_origin":'(TITLE:signature* OR TITLE:"gene sets") AND (TITLE:stromal OR TITLE:misinterpretation OR TITLE:"cellular origin") AND (TITLE_ABS:stromal OR TITLE_ABS:stroma) AND (BODY:"single-cell" OR BODY:"single cell") AND (TITLE_ABS:cancer* OR TITLE_ABS:tumor* OR TITLE_ABS:tumour*)',
}
pre=f'{FTsc} AND {FTc} AND (TITLE:deconvolution OR TITLE:"cell type signatures" OR TITLE:"immune signatures" OR TITLE:"immune cell signatures" OR TITLE:"cell type specificity") AND (TITLE_ABS:benchmark* OR TITLE_ABS:specificity OR TITLE_ABS:validation OR TITLE_ABS:comparison OR TITLE_ABS:performance)'
precycle=f'{FTc} AND (TITLE_ABS:Th2 OR TITLE_ABS:"T helper 2") AND (TITLE_ABS:proliferation OR TITLE_ABS:"cell cycle") AND (TITLE_ABS:signature* OR TITLE_ABS:infiltration OR TITLE_ABS:transcriptom*)'
plans=[(k,"PubMed",q+" AND "+PMDATE) for k,q in pm.items()]
plans += [(k,"Europe PMC full text",q+' AND IN_EPMC:Y AND '+DATE) for k,q in ep.items()]
for site in ("bioRxiv","medRxiv"):
 for label,query in [("bench",pre),("cycle",precycle),("families",f'{FTfam} AND {FTsc} AND {FTc} AND (TITLE:deconvolution OR TITLE:benchmark* OR TITLE:signature*)')]:
  plans.append((site+"_"+label,site,query+f' AND SRC:PPR AND PUBLISHER:"{site}" AND '+DATE))

def request(url,params,path,fmt="json"):
    if not path.exists():
        for attempt in range(4):
            try:
                r=requests.get(url,params=params,timeout=(12,75))
                r.raise_for_status()
                if fmt=="json":r.json()
                elif b"PubmedArticleSet" not in r.content:raise ValueError("invalid PubMed XML")
                path.write_bytes(r.content)
                break
            except (requests.RequestException,ValueError):
                if attempt==3:raise
                time.sleep(1.5+attempt*2)
    b=path.read_bytes()
    return json.loads(b.decode("utf-8")) if fmt=="json" else b

def search(plan):
    key,site,query=plan; folder=RAW/key; folder.mkdir(parents=True,exist_ok=True)
    rows=[]
    if site=="PubMed":
        j=request(EUTIL+"esearch.fcgi",dict(db="pubmed",term=query,retmode="json",retmax=9999),folder/"esearch.json")["esearchresult"]
        ids=j["idlist"];count=int(j["count"])
        if count!=len(ids):raise ValueError(f"PubMed retrieval incomplete {key}")
        for start in range(0,len(ids),120):
            xml=request(EUTIL+"efetch.fcgi",dict(db="pubmed",id=",".join(ids[start:start+120]),retmode="xml"),folder/f"records_{start}.xml","xml")
            for a in BeautifulSoup(xml,"xml").find_all("PubmedArticle"):
                art=a.find("Article");d=a.find("PubmedData")
                def aid(k): 
                    x=d.find("ArticleIdList",recursive=False).find("ArticleId",IdType=k,recursive=False);return x.text if x else ""
                date=art.find("ArticleDate") or art.find("PubDate")
                rows.append([aid("pubmed"),aid("doi"),aid("pmc"),art.ArticleTitle.get_text(" ",strip=True),art.Abstract.get_text(" ",strip=True) if art.Abstract else "",art.Journal.Title.text, date.get_text("-",strip=True),", ".join((x.LastName.text if x.LastName else x.get_text(" ",strip=True)) for x in art.find_all("Author")[:4])])
        endpoint=EUTIL+"esearch.fcgi"
    else:
        cursor="*";page=1
        while True:
            j=request(EPMC,dict(query=query,format="json",resultType="core",pageSize=200,cursorMark=cursor),folder/f"results_{page}.json")
            count=int(j["hitCount"])
            for v in j["resultList"]["result"]:
                rows.append([v.get("pmid") or v.get("id",""),v.get("doi",""),v.get("pmcid",""),v.get("title",""),BeautifulSoup(v.get("abstractText",""),"html.parser").get_text(" ",strip=True),v.get("journalTitle") or v.get("bookOrReportDetails",{}).get("publisher",""),v.get("firstPublicationDate",""),v.get("authorString","")])
            if len(rows)>=count:break
            next_cursor=j.get("nextCursorMark")
            if not next_cursor or cursor==next_cursor:raise ValueError(f"truncated EPMC {key}")
            cursor=next_cursor;page+=1
        endpoint=EPMC
    if len(rows)!=count:raise ValueError((key,len(rows),count))
    print(key,count,flush=True)
    audit=dict(query_id=key,resource=site,endpoint=endpoint,search_query=query,from_date=START,through_date=END,search_date=END,hits=count,retrieved=len(rows))
    return audit,[[key,site,*r] for r in rows]

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    rows=[];logs=[]
    # PubMed calls are serial; database search lanes run concurrently.
    def pmsearch():return [search(p) for p in plans if p[1]=="PubMed"]
    with ThreadPoolExecutor(4) as pool:
        futures=[pool.submit(pmsearch)]+[pool.submit(search,p) for p in plans if p[1]!="PubMed"]
        for i,f in enumerate(futures):
            for audit,records in (f.result() if i==0 else [f.result()]):logs.append(audit);rows.extend(records)
    d=pd.DataFrame(rows,columns=["query_id","database","source_id","doi","pmcid","title","abstract","source","publication_date","authors"])
    d["record_key"]=d.apply(lambda r:r.doi.strip().lower() if str(r.doi).strip() else re.sub(r"[^a-z0-9]","",r.title.lower()),axis=1)
    d.to_csv(OUT/"search_records.tsv.gz",index=False,sep="\t",compression={"method":"gzip","mtime":0})
    uniq=d.drop_duplicates("record_key").copy()
    uniq=uniq.drop(columns=["query_id","database"]).merge(d.groupby("record_key").query_id.agg(lambda v:"|".join(sorted(set(v)))).rename("query_ids"),on="record_key")
    uniq.to_csv(OUT/"unique_records.tsv.gz",index=False,sep="\t",compression={"method":"gzip","mtime":0})
    pd.DataFrame(logs).to_csv(OUT/"search_log.tsv",index=False,sep="\t")
    print("query occurrences",len(d),"deduplicated reports",len(uniq))
if __name__=="__main__":main()

