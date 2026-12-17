"""Verify the four possible residues at degree 36 in the ordinary square of 216000.

Run beside nonunit36.py and ratio-masks.py, or pass the directory containing
them. This adds the two uniform identities to the earlier transport conditions.
"""
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import runpy
import sys

if not __debug__:
    raise RuntimeError('Run without -O.')
here=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
with redirect_stdout(StringIO()):
    odd=runpy.run_path(here/'ratio-masks.py')
    even=runpy.run_path(here/'nonunit36.py')

lists=[]
for x,sizes,rho,B,marks in even['marked']():
    if not any(x[j]==4 and m for j,m in enumerate(marks)):
        continue
    if {r for r,m in zip(rho,marks) if m}!={2}:
        continue
    assert all(marks) and all(a==4 for a in x)
    assert all(sum(row)==-1 for row in B)
    lists.append(sizes)
assert sorted(lists)==[(1,),(1,1),(1,1,1,1),(2,),(2,2)]
print('Even case at residue 2',sorted(lists))

counts=[]
for r0 in range(1,5):
    out=Counter()
    for shape,x,rho,B,active,i in odd['shapes'](4):
        # On a five-free neutral row, rho determines its entire membership
        # mask. The marked entry i must be in U. No guess is necessary.
        if rho[i]%5!=r0:
            continue
        if any(d%5 and t%5 not in (0,r0) for d,t in zip(x,rho)):
            continue
        f=[a if r%5==r0 else 0 for a,r in zip(x,rho)]
        if any((r0*sum(v*w for v,w in zip(row,f))-3*a)%5
               for a,row in zip(x,B)):
            continue
        if r0==1:
            assert shape in ('W','9')
            assert f[0]==4 and f[1:].count(4)==1 and len([v for v in f if v%5])==2
            c=2*(rho[0]-1)
            assert c in (-20,100,-500)
            if shape=='9':
                assert sorted(x)==sorted([4,4,c])
        if r0==2:
            assert x==[4] and shape=='1' and B==[[-1]]
        out[shape]+=1
    counts.append(sum(out.values()))
    print('Odd case at residue',r0,sorted(out.items()))
assert counts==[12,1,3,0]
