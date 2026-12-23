"""Read-only reproduction checks. Run from any directory using Python 3.12."""
from pathlib import Path
import sys, os, hashlib, subprocess, re, argparse
base=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument("--science",action="store_true",help="also run holdout, recount, symbolic and numerical checks")
args=parser.parse_args()
def check(ok,why):
    if not ok: raise SystemExit(why)
manifest=base/"SHA256SUMS"
lines=manifest.read_text(encoding="utf-8").splitlines()
for line in lines:
    sha,name=line.split(None,1)
    f=(base/name).resolve()
    check(base in f.parents and f.is_file() and hashlib.sha256(f.read_bytes()).hexdigest()==sha,"Missing or changed file: "+name)
print("PASS hashes",len(lines),flush=True)
for f in base.rglob("*.md"):
    for path in re.findall(r'\]\(([^)]+)\)',f.read_text(encoding="utf-8-sig")):
        if path.startswith(('http://','https://','#')):continue
        p=(f.parent/path.split('#')[0]).resolve()
        check(base in p.parents and p.exists(),"Broken link in "+f.name+": "+path)
print("PASS local links",flush=True)
folder={22:base/'research'}
for i in range(21,15,-1):folder[i]=folder[i+1]/('v%d'%i)
env={**os.environ,"OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1","OMP_NUM_THREADS":"1","PYTHONUTF8":"1"}
env.pop("PYTHONOPTIMIZE",None)
def run(i,name,*markers):
    f=folder[i]/name
    c=subprocess.run([sys.executable,'-B','-X','utf8',f.name],cwd=f.parent,env=env,encoding='utf-8',capture_output=True)
    check(c.returncode==0 and all(m in c.stdout for m in markers),'Check failed: '+name+'\n'+c.stdout+'\n'+c.stderr)
    print("PASS",i,name,flush=True)
run(20,'flat.py','COLD TRANSFER CERTIFICATE PASSED','0.85969794')
run(22,'divisors.py','tested 28578')
run(18,'reviews/certify57.py','boundary residual','0.00030947')
run(19,'witness.py','VERIFIED','-0.00027724')
run(19,'rank.py','VERIFIED','0.06663','-0.01989')
run(20,'spectrum.py','INTEGER CHECKS PASSED','negative 89 positive 32')
run(20,'subsets.py','ALL SUBSET TESTS PASSED','masks [220]')
if args.science:
    run(18,'reviews/counts57.py','gate 2.82 4.99','[8, 0, 0]')
    run(18,'reviews/weights_check.py','-133835/57344')
    run(18,'holdout.py','number 19 total 100000')
    run(22,'audit.py','checks passed')
print("Finished. These tests do not certify the proofs or the infinite-volume limit.")
