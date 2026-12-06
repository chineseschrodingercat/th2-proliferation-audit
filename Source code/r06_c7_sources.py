"""Fetch C7 source annotations for the R06 endpoint-blind review; GEO matrix reads stop at the expression header."""
from pathlib import Path
import csv,gzip,html,io,json,re,time,zipfile
from concurrent.futures import ThreadPoolExecutor
import requests
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'Data/raw/R06/C7'
O=ROOT/'Data/derived/round06/P2'
BROAD='https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/'
EUTIL='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def fetch(url,path,params=None):
    if path.exists(): return path.read_bytes()
    r=requests.get(url,params=params,timeout=(10,60));r.raise_for_status()
    path.write_bytes(r.content);return r.content
def geo_sources():
    return {r['accession']:r for p in sorted((D/'GEO').glob('SeriesSource_*.json')) for k,r in json.loads(p.read_bytes())['result'].items() if isinstance(r,dict) and 'accession' in r}
def matrix(acc,platform):
    """Archive metadata only; omit extraction, infection, transfection and assay protocols."""
    prefix=acc[:-3]+'nnn';stem=acc+('-GPL'+platform if platform else '')
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{acc}/matrix/{stem}_series_matrix.txt.gz'
    path=D/'GEO'/f'{stem}.json'
    if path.exists():return
    fields={'title','geo_accession','source_name_ch1','organism_ch1','characteristics_ch1','description','growth_protocol_ch1','treatment_protocol_ch1','platform_id'}
    for attempt in range(3):
        try:
            cols=[]
            with requests.get(url,stream=True,timeout=(6,16)) as r:
                r.raise_for_status()
                with gzip.GzipFile(fileobj=r.raw) as f:
                    for line in f:
                        if line.startswith(b'!series_matrix_table_begin'):break
                        if not line.startswith(b'!Sample_'):continue
                        values=next(csv.reader([line.decode('utf-8','replace').rstrip('\n\r')],delimiter='\t'))
                        key=values[0].removeprefix('!Sample_')
                        if key in fields:cols.append((key,values[1:]))
            if not cols:raise ValueError('empty metadata')
            rows=[{} for i in range(len(cols[0][1]))]
            for key,vals in cols:
                for row,value in zip(rows,vals):
                    if value: row[key]=(row.get(key,'')+' | '+value).strip(' |')
            path.write_text(json.dumps({'source':url,'samples':rows},ensure_ascii=False),encoding='utf-8');return
        except Exception as err:
            if attempt==2:return (stem,str(err))
    return
def main():
    (D/'GEO').mkdir(parents=True,exist_ok=True);O.mkdir(parents=True,exist_ok=True)
    fetch(BROAD+'c7.immunesigdb.v2025.1.Hs.json',D/'Broad_C7_2025.1.Hs.json')
    arc='msigdb_v2025.1.Hs.xml.zip';fetch(BROAD+arc,D/arc)
    with zipfile.ZipFile(D/arc) as z:
        info={}
        for line in z.open(z.namelist()[0]):
            if b'SUB_CATEGORY_CODE="IMMUNESIGDB"' not in line:continue
            row={k.decode():html.unescape(v.decode('utf-8','replace')) for k,v in re.findall(rb'([A-Z_]+)="([^"]*)"',line) if not k.startswith(b'MEMBERS')}
            info[row['STANDARD_NAME']]=row
    assert len(info)==4872
    (O/'c7_release_metadata.json').write_text(json.dumps(info,ensure_ascii=False),encoding='utf-8')
    codes=sorted({m[1] for n in info if (m:=re.match(r'(GSE\d+)_',n))},key=lambda x:int(x[3:]))
    for i in range(0,len(codes),50):
        ids=','.join(str(200000000+int(c[3:])) for c in codes[i:i+50])
        fetch(EUTIL+'esummary.fcgi',D/'GEO'/f'SeriesSource_{i:03}.json',dict(db='gds',retmode='json',id=ids))
    extras=['GSE49910','GSE24759','GSE22886','GSE1323','GSE6740']
    fetch(EUTIL+'esummary.fcgi',D/'GEO'/'Discovery_source.json',dict(db='gds',retmode='json',id=','.join(str(200000000+int(c[3:])) for c in extras)))
    src=geo_sources()
    src.update({r['accession']:r for r in json.loads((D/'GEO'/'Discovery_source.json').read_bytes())['result'].values() if isinstance(r,dict) and r.get('accession')})
    combinations=[]
    for k,r in src.items():
        if 'Homo sapiens' not in r.get('taxon',''):continue
        platforms=r.get('gpl','').split(';')
        combinations.extend([(k,'')] if len(platforms)==1 else [(k,i) for i in platforms])
    with ThreadPoolExecutor(8) as ex:
        errors=[x for x in ex.map(lambda c:matrix(*c),combinations) if x]
    (O/'c7_geo_matrix_errors.json').write_text(json.dumps(errors,indent=2)+'\n',encoding='utf-8')
    print('source accessions',len(src),'series/platform metadata files',len(combinations)-len(errors),'failed',len(errors))
if __name__=='__main__':main()
