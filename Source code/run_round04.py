"""Replay fourth-round sources, T1--T5, signed-value sensitivity and verification."""
import argparse,gzip,hashlib,json,os,shutil,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from run import ROOT,CODE,digest,inputs
from r04_common import BASE,WORK

def execute(file,*args,env=None,log=None):
    runner=["Rscript","--vanilla"] if file.endswith(".R") else [sys.executable,"-B","-u","-X","utf8"]
    subprocess.run([*runner,str(CODE/file),*args],cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
def t1(env,log):
    execute("r04_pan.py","all",env=env,log=log);execute("r04_cox_batch.py",env=env,log=log)
    execute("r04_gate.py",env=env,log=log);execute("r04_influence.R",env=env,log=log)
    signed=dict(env,R04_SIGNED="1");execute("r04_pan.py","all",env=signed,log=log);execute("r04_cox_batch.py",env=signed,log=log)
def t4sc(env,log):
    execute("r04_sc_aggregate.py","renal","wu","crc","lung_setup",env=env,log=log)
    with gzip.open(next((BASE/"GSE131907").glob("*.rds.gz")),"rb") as src,(WORK/"lung_matrix.rds").open("wb") as dst:
        shutil.copyfileobj(src,dst,2**20)
    execute("r04_lung.R",env=env,log=log);execute("r04_sc_aggregate.py","lung_finish",env=env,log=log)
def other(env,log):
    for file in ["r04_t2.py","r04_t2.R","r04_depmap.py","r04_perturb.py"]:execute(file,env=env,log=log)
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--check",action="store_true");parser.add_argument("--fetch",action="store_true")
    args=parser.parse_args();inputs(args.fetch,"r04_source_manifest.tsv")
    for name,value in json.loads((ROOT/"Protocol/r04_lock.json").read_bytes())["files"].items():assert digest(ROOT/name)==value,name
    for name,value in json.loads((ROOT/"Protocol/r04_dependencies.json").read_bytes()).items():assert digest(ROOT/name)==value,name
    if not args.check:
        env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",R04_SIGNED="0")
        logdir=WORK/"logs";logdir.mkdir(exist_ok=True)
        execute("r04_xcell.R",env=env)
        def lane(fn):
            with (logdir/(fn.__name__+".log")).open("w",encoding="utf-8") as h:fn(env,h)
        with ThreadPoolExecutor(3) as pool:list(pool.map(lane,[t1,t4sc,other]))
        for file in ["r04_sources.py","r04_extra_checks.py","verify_round04.py"]:execute(file,env=env)
    print("Round-four inputs and locked protocol verified.")
if __name__=="__main__":main()

