"""Neutral orbit check at a marked 36 and rho=2."""
from pathlib import Path
import runpy
from contextlib import redirect_stdout
from io import StringIO
here=Path(__file__).resolve().parent
with redirect_stdout(StringIO()):
    masks=runpy.run_path(here/'ratio-masks.py')
    neutral=runpy.run_path(here/'nonunit36.py')
e=[]
for a,l,r,B,m in neutral['marked']():
    if not any(t and y==4 for t,y in zip(m,a)):continue
    if any(t and x!=2 for x,t in zip(r,m)):continue
    assert all(m) and set(a)=={4}
    assert all(sum(row)==-1 for row in B)
    e.append((a,l))
print('Even choices',e)
assert sorted(e)==sorted([((4,),(1,)),((4,),(2,)),((4,4),(1,1)),((4,4),(2,2)),((4,4,4,4),(1,1,1,1))])
o=[]
for s,x,r,i,m,w in masks['masked'](4,2):
    if m[i] and all((u-2*e)%5==0 and (2*v-3*b)%5==0
                    for b,u,e,v in zip(x,r,m,w) if b%5):
        o.append((s,x,i,m,r,w))
print('Odd choices',o)
assert o==[('1',[4],0,(1,),[-3],[-4])]

