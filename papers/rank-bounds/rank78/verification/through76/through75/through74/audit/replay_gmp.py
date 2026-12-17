"""All-arbitrary-precision replay of the denominator recursion at different intermediate cutoffs.

Use this independently of the main arithmetic and theorem checks in census.py.
Run with path to verification/rank as the first argument.
Append --eight for just the eight previously open recursive profiles. Standard output is a TSV audit trail.
"""
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
assert __debug__ and (len(sys.argv)==2 or sys.argv[2:]==['--eight'])
eight='--eight' in sys.argv[2:]
src=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(src))
import census
assert census.RANK==74
rows=list(census.jobs())
assert hashlib.sha256(''.join(f'{i} {row}\n' for i,row in enumerate(rows)).encode()).hexdigest()=='48b42f30148ba7adaf9b691fed09de13a058cbf2e5df937991ccbe92c4104e80'
groups,cases=census.new_profiles.separate(rows)
special=(512,728,730,530,564,540,541,549)
jobmap=dict(cases)
assert set(special)<=jobmap.keys()
order=list(special)+[i for i in sorted(jobmap,reverse=True) if i not in special]
assert len(order)==len(set(order))==1879 and set(order)==jobmap.keys()
if eight: order=list(special)
print('profile','cutoff','nodes','prefixes',sep='\t',flush=True)
with tempfile.TemporaryDirectory() as directory:
    wide=Path(directory)/'wide'
    subprocess.run(['g++','-std=c++17','-O3','-DWIDE',str(src/'search.cpp'),
                    '-lgmpxx','-lgmp','-o',str(wide)],check=True)
    for i in order:
        row=jobmap[i]
        cuts=(350,7000,55000,410000,4200000,41000000,300000000) if row[2]>=6 else (3400,70000,410000,4200000,41000000,300000000)
        old,pending=0,{}
        for cutoff in cuts:
            pending,nodes=census.sweep(wide,[(i,row)],cutoff,old,pending)
            print(i,cutoff,nodes,len(pending.get(i,[])),sep='\t',flush=True)
            if not pending:
                break
            old=cutoff
        assert not pending
