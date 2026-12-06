import os,subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from r04_common import WORK,ROOT
keys=[f.stem for f in sorted((WORK/("pan_signed" if os.environ.get("R04_SIGNED")=="1" else "pan")).glob("*.npz"))]
def run(k):
    subprocess.run(["Rscript","--vanilla",str(ROOT/"Source code/r04_pan_cox.R"),k],check=True)
    print("cox",k,flush=True)
with ThreadPoolExecutor(6) as ex:list(ex.map(run,keys))

