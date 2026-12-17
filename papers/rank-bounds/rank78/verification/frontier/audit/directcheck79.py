"""Check the assignment of all 2665 nominal jobs, including the four extra theorems."""
from ast import literal_eval
from pathlib import Path
from collections import Counter
import csv,sys
assert __debug__
base=Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).resolve().parent
def read(t):
    with (base/(t+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def vector(t):return [] if t=='-' else list(map(int,t.split(',')))
parents=read('profiles')
children=read('recursive')
assert len(parents)==4196 and len(children)==2965
eligible=set()
byparent=Counter()
for i,row in enumerate(parents):
    assert int(row['id'])==i
    if row['exclusion']!='recursion':continue
    if int(row['m'])!=6 or vector(row['S'])!=[2,3,5,7,11,13]:continue
    if vector(row['j'])!=[0,0,1,2,0,1]:continue
    edges=vector(row['edge_products'])
    if int(row['dense_product'])%11 and all(e%11 for e in edges):
        assert vector(row['exponents'])[4]>=3 and vector(row['digits'])[4]>=1
        eligible.add(i)
assert eligible=={3066,3067,3272,3273}
targets={}
retained=set()
for row in children:
    i,j=map(int,(row['preliminary'],row['job']))
    byparent[i]+=1
    if i in eligible:
        assert row['children']=='1' and row['refined']=='0' and j not in targets
        targets[j]=i
    else:
        retained.add(j)
assert targets=={1879:3066,1880:3067,2003:3272,2004:3273}
assert retained.isdisjoint(targets) and retained|targets.keys()==set(range(2665))
assert set(byparent)=={i for i,row in enumerate(parents) if row['exclusion']=='recursion'}
assert len(byparent)==2480 and len(retained)==2661
assert sum(byparent.values())-4==2961
support=Counter()
for s in (base/'jobs.txt').read_text().splitlines():
    k,t=s.split(' ',1)
    if int(k) in retained:support[literal_eval(t)[2]]+=1
assert support=={4:509,5:1266,6:853,7:33}
print('Direct jobs and their unique preliminary parents',sorted(targets.items()))
print('Disjoint coverage',len(parents)-len(byparent)+4,'direct parents',len(byparent)-4,'recursive parents')
print('Recursive assignments',sum(byparent.values())-4,'distinct jobs',len(retained))
print('Remaining counts',sorted(support.items()))
