"""Independent release verification of the C7 reference panel, without outcome inputs."""
from pathlib import Path
import csv,hashlib,json,subprocess,sys
from collections import defaultdict
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'Data/derived/round06/P2'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def verify():
    with (OUT/'c7_metadata.tsv').open(encoding='utf-8',newline='') as f:records=list(csv.DictReader(f,delimiter='\t'))
    gene_sets=json.loads((OUT/'c7_sets.json').read_bytes());source={}
    for line in (ROOT/'Data/raw/R05/reference_access/C7_ImmuneSigDB.gmt').read_text(encoding='utf-8').splitlines():
        name,_,*members=line.split('\t');source[name]=members
    assert len(records)==len(gene_sets)==80 and {r['signature'] for r in records}==set(gene_sets)
    pairs=defaultdict(list)
    for r in records:
        n=r['signature'];assert source[n]==gene_sets[n] and r['primary']=='False'
        assert (n.endswith('_UP'), n.endswith('_DN'))==(r['source_arm']=='A',r['source_arm']=='B')
        active=bool(r['pair_id']);assert active!=bool(r['secondary_pair_id'])
        pairs[active,r['pair_id'] if active else r['secondary_pair_id']].append(r)
    for (active,k),members in pairs.items():
        assert len(members)==2 and len({r['cluster'] for r in members})==1
        a,b=members;expected={'activated','resting'} if active else {'progenitor','resting'}
        assert {a['exposure'],b['exposure']}==expected
        assert a['source_compatible_GSM'] and b['source_compatible_GSM']
        assert not set(a['source_compatible_GSM'].split('|'))&set(b['source_compatible_GSM'].split('|'))
    lock=json.loads((OUT/'c7_lock.json').read_bytes())
    for name,sha in lock['inputs_and_outputs'].items():assert digest(ROOT/name)==sha,name
    files=['c7_sets.json','c7_metadata.tsv','c7_comparison_screen.tsv','c7_lock.json']
    before={n:digest(OUT/n) for n in files}
    subprocess.run([sys.executable,str(ROOT/'Source code/r06_c7_blind.py')],cwd=ROOT,capture_output=True,check=True)
    assert before=={n:digest(OUT/n) for n in files}
    result={'verified_lock_items':len(lock['inputs_and_outputs']),'verified_gmt_lists':len(gene_sets),'pairs_checked':len(pairs),'exact_replay_sha256':before}
    (OUT/'c7_independent_verification.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8');print(result)
if __name__=='__main__':verify()
