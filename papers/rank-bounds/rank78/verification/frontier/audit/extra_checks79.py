"""Repeat the supporting checks, including the nonsquare and odd-square cases.

Run from any directory with Python 3.10 or later and assertions enabled.
This archival driver checks only the reduction. No complete rank-78 transcript exists.
"""
from pathlib import Path
import os, subprocess, sys, tempfile
if not __debug__:raise RuntimeError('Enable Python assertions')
audit=Path(__file__).resolve().parent
rank=audit.parent/'rank'
env={**os.environ,'PYTHONHASHSEED':'0','PYTHONDONTWRITEBYTECODE':'1'}
for name in ('PYTHONOPTIMIZE','RANK_SANITIZE'):env.pop(name,None)

def check(path,*args,expected):
    text=subprocess.check_output([sys.executable,'-B',str(path),*map(str,args)],env=env,cwd=tmp)
    assert text==expected.read_bytes(),('Transcript mismatch',path,expected)
    print('Passed',path.relative_to(audit.parent),flush=True)

with tempfile.TemporaryDirectory() as d:
    tmp=Path(d)
    for name in ('nonsquare','odd','two79','u4','qthree79','mixcube79'):
        check(rank/(name+'.py'),expected=rank/(name+'.out'))
    check(audit/'coverage79.py',rank,tmp,'--profiles-only',expected=audit/'early.out')
    for name in ('activities.tsv','families.tsv','prime_sets.tsv','profiles.tsv','profiles.txt','recursive.tsv','jobs.txt'):
        assert (tmp/name).read_bytes()==(audit/name).read_bytes(),name
    check(audit/'branches79.py',rank,expected=audit/'branches.tsv')
    check(audit/'updates79.py',rank,expected=audit/'updates.tsv')
    for name in ('reductions79','crt79','ranges79','modsix79','units79'):
        check(audit/(name+'.py'),rank,expected=audit/(name+'.out'))
    check(audit/'partition79.py',rank,tmp,tmp/'refinements.tsv',expected=audit/'partition79.out')
    assert (tmp/'refinements.tsv').read_bytes()==(audit/'refinements.tsv').read_bytes()
    check(audit/'check379.py',tmp,expected=audit/'check379.out')
    check(audit/'check71179.py',expected=audit/'check71179.out')
    check(audit/'directcheck79.py',tmp,expected=audit/'directcheck79.out')
    check(audit/'dispositions79.py',tmp,expected=audit/'dispositions79.out')
    for name in ('final_profiles.tsv','final_assignments.tsv','final_jobs.txt'):
        assert (tmp/name).read_bytes()==(audit/name).read_bytes(),name
    check(audit/'families79.py',tmp,expected=audit/'families79.out')
    for name in ('final_families.tsv','final_prime_sets.tsv'):
        assert (tmp/name).read_bytes()==(audit/name).read_bytes(),name
    check(audit/'direct79.py','--check-only',expected=audit/'direct79.out')
    check(audit/'audit479.py',rank,tmp/'jobs.txt',expected=audit/'audit479.out')
    check(audit/'switches79.py',rank,expected=audit/'switches.tsv')
print('Supporting checks passed. The rank-78 recursion remains open.')
