"""Narrow, read-only replay of the finite-volume claim. No third-party modules."""
import csv, subprocess, sys, os
from pathlib import Path
assert __debug__, "Keep assertions enabled"
p=Path(__file__).resolve().parent/'research'/'v21'/'v20'/'v19'
env=os.environ.copy()
env.pop('PYTHONOPTIMIZE',None)
r=subprocess.run([sys.executable,'-B','witness.py'],cwd=p,env=env,capture_output=True,encoding='utf-8',check=True)
assert r.stdout.strip().endswith("VERIFIED")
assert r.stdout.strip()=='\n'.join((p/'witness.txt').read_text(encoding="utf-8-sig").strip().splitlines()[1:])
print(r.stdout.strip())
with (p/'v18'/'embedding.csv').open(encoding='utf-8-sig',newline='') as f:
    rows=list(csv.DictReader(f))
for n,total,hit in [(171,256,1),(399,128,0)]:
    z=[x for x in rows if int(x['N'])==n and float(x['coupling'])==1]
    assert len(z)==total and len(set(x['sample'] for x in z))==total
    match=[x for x in z if abs(float(x['signed_delta']))<.001]
    both=[x for x in match if max(int(x['a0']),int(x['b0']))<n//10 and int(x['c0'])>=n//2-1]
    assert len(match)==hit and len(both)==0
    print('N',n,'samples',total,'frequency matches',len(match),'joint matches',len(both))
