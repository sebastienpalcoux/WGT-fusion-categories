"""Classify the final tables by support, family and number of fours.

Run with the directory containing the final disposition tables. The new
files list the number of direct and recursive parents, assignments and
distinct recursive jobs in each group.
"""
from pathlib import Path
from ast import literal_eval
from collections import Counter,defaultdict
import csv,sys
assert __debug__ and len(sys.argv)==2
root=Path(sys.argv[1])

def load(name):
    with (root/name).open() as f:return list(csv.DictReader(f,delimiter='\t'))

def support(t):
    return tuple(int(x) for x in t.split(','))

parents=load('final_profiles.tsv')
assignment=load('final_assignments.tsv')
jobs={}
for line in (root/'final_jobs.txt').read_text().splitlines():
    k,t=line.split(' ',1)
    assert int(k) not in jobs
    jobs[int(k)]=literal_eval(t)
assert len(parents)==4196 and len(assignment)==2961 and len(jobs)==2661
children=defaultdict(list)
for r in assignment:
    i,j=int(r['preliminary']),int(r['job'])
    s=support(parents[i]['S'])
    k=len(s)
    assert jobs[j][:k+3]==(78,int(parents[i]['m']),k,*s)
    assert j not in children[i]
    children[i].append(j)
assert set(children)=={int(p['id']) for p in parents if p['exclusion']=='recursion'}
assert set(jobs)=={j for a in children.values() for j in a}
assert len(children)==2476

def publish(file,keys,count_m):
    groups=defaultdict(list)
    for i,p in enumerate(parents):
        assert int(p['id'])==i
        groups[tuple(p[x] for x in keys)].append(i)
    def numeric(t):
        return tuple(support(a) for a in t)
    totals=[0]*5
    only_direct=[]
    with (root/file).open('w') as f:
        ms=(0,1,2,3,4,6,8) if count_m else ()
        print(*keys,'preliminary','direct','recursive','assignments','jobs',*('m'+str(m) for m in ms),file=f,sep='\t')
        for name in sorted(groups,key=numeric):
            ids=groups[name]
            n=sum(i in children for i in ids)
            rows=[j for i in ids for j in children.get(i,())]
            if n==0:only_direct.append(name)
            stats=(len(ids),len(ids)-n,n,len(rows),len(set(rows)))
            for i,u in enumerate(stats):totals[i]+=u
            counts=Counter(int(parents[i]['m']) for i in ids)
            print(*name,*stats,*(counts[m] for m in ms),file=f,sep='\t')
    assert totals==[4196,1720,2476,2961,2661]
    print(file,'groups',len(groups),'totals',*totals)
    return only_direct

publish('final_families.tsv',('k','m'),False)
only=publish('final_prime_sets.tsv',('k','S'),True)
assert len(only)==7
print('Supports with only direct exclusions',*(s for k,s in only))
