"""Run the supporting rank checks from a clean temporary directory (Python 3.10+)."""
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
    check(audit/'coverage75.py',rank,tmp,expected=audit/'coverage75.out')
    for name in ('activities.tsv','families.tsv','prime_sets.tsv','profiles.tsv','profiles.txt'):
        assert (tmp/name).read_bytes()==(audit/name).read_bytes(),name
    check(audit/'branches75.py',rank,expected=audit/'branches.tsv')
    check(audit/'reductions75.py',rank,expected=audit/'reductions75.out')
    for name in ('independent','packet711'):
        check(audit/'m4'/(name+'.py'),expected=audit/'m4'/(name+'.log'))
    check(audit/'m6/verify.py',expected=audit/'m6/verify.log')
print('All supporting rank checks passed.')
