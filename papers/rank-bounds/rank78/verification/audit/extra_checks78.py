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
    check(audit/'coverage78.py',rank,tmp,expected=audit/'coverage78.out')
    for name in ('activities.tsv','families.tsv','prime_sets.tsv','profiles.tsv','profiles.txt','recursive.tsv','jobs.txt'):
        assert (tmp/name).read_bytes()==(audit/name).read_bytes(),name
    check(audit/'branches78.py',rank,expected=audit/'branches.tsv')
    check(audit/'updates78.py',rank,expected=audit/'updates.tsv')
    check(audit/'reductions78.py',rank,expected=audit/'reductions78.out')
    check(audit/'crt78.py',rank,expected=audit/'crt78.out')
    check(audit/'ranges78.py',rank,expected=audit/'ranges78.out')
    check(audit/'partition78.py',rank,tmp,tmp/'refinements.tsv',expected=audit/'partition78.out')
    assert (tmp/'refinements.tsv').read_bytes()==(audit/'refinements.tsv').read_bytes()
    check(audit/'quartets78.py',expected=audit/'quartets78.out')
    check(audit/'pairheight78.py',expected=audit/'pairheight78.out')
    check(audit/'units78.py',expected=audit/'units78.out')
    check(audit/'modsix78.py',rank,expected=audit/'modsix78.out')
    check(audit/'audit478.py',rank,tmp/'jobs.txt',expected=audit/'audit478.out')
    check(audit/'switches78.py',rank,expected=audit/'switches.tsv')
print('All supporting rank checks passed.')

