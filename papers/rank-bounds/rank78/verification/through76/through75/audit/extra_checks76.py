"""Reproduce the supplemental rank checks from a fresh working directory."""
from pathlib import Path
import subprocess,sys,tempfile
assert __debug__
audit=Path(__file__).resolve().parent
rank=audit.parent/'rank'

def check(path,*args,expected):
    text=subprocess.check_output([sys.executable,'-B',str(path),*map(str,args)],cwd=tmp)
    assert text==expected.read_bytes(),('Transcript mismatch',path,expected)
    print('Passed',path.relative_to(audit.parent),flush=True)

with tempfile.TemporaryDirectory() as d:
    tmp=Path(d)
    check(rank/'nonsquare.py',expected=rank/'nonsquare.out')
    check(rank/'odd.py',expected=rank/'odd.out')
    check(audit/'coverage76.py',rank,tmp,expected=audit/'coverage76.out')
    for name in ('activities.tsv','families.tsv','prime_sets.tsv','profiles.tsv','profiles.txt','recursive.tsv'):
        assert (tmp/name).read_bytes()==(audit/name).read_bytes(),name
    check(audit/'branches76.py',rank,expected=audit/'branches.tsv')
    check(audit/'reductions76.py',rank,expected=audit/'reductions76.out')
    check(audit/'partition76.py',tmp,expected=audit/'partition76.out')
    check(audit/'families76.py',tmp,expected=audit/'supplement.tsv')
    for name in ('fusion713','symmetric713','twins76','sevenfusion76','packet71176'):
        check(audit/(name+'.py'),expected=audit/(name+'.out'))
    check(audit/'switches76.py',rank,expected=audit/'switches.tsv')
print('All supporting rank checks passed.')

