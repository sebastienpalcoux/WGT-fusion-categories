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
    check(audit/'coverage77.py',rank,tmp,expected=audit/'coverage77.out')
    for name in ('activities.tsv','families.tsv','prime_sets.tsv','profiles.tsv','profiles.txt','recursive.tsv'):
        assert (tmp/name).read_bytes()==(audit/name).read_bytes(),name
    check(audit/'branches77.py',rank,expected=audit/'branches.tsv')
    check(audit/'updates77.py',rank,expected=audit/'updates.tsv')
    check(audit/'reductions77.py',rank,expected=audit/'reductions77.out')
    check(audit/'crt77.py',rank,expected=audit/'crt77.out')
    check(audit/'ranges77.py',rank,expected=audit/'ranges77.out')
    check(audit/'partition77.py',rank,tmp,expected=audit/'partition77.out')
    check(audit/'leaves77.py',expected=audit/'leaves77.out')
    check(audit/'high77.py',expected=audit/'high77.out')
    check(audit/'switches77.py',rank,expected=audit/'switches.tsv')
print('All supporting rank checks passed.')

