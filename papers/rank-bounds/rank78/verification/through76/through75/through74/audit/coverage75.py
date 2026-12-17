"""Check support and activity enumeration independently, catalog profiles and audit replay accounting.

Call with two positional arguments, the path to verification/rank and an output directory.
This checks the enumeration under (sq:basicrank) and the profile crosswalk.
The mathematical implications of each exclusion require the accompanying proof.
"""
import sys
from collections import Counter
from hashlib import sha256
from math import isqrt,prod
from pathlib import Path
import re
assert __debug__ and len(sys.argv)==3
src,out=map(lambda p: Path(p).resolve(),sys.argv[1:])
out.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(src))
import census
R=74
assert census.RANK==R

# Generate the supports by adjoining one prime at a time without using a
# limit on the number of factors. For each support a squarefree divisor
# represents its set of prime divisors. Divisibility is then inclusion.
def supports():
    odd=[p for p in range(3,R+1,2) if min((p%d for d in range(2,isqrt(p)+1)),default=1)>0]
    stack=[((2,),R-1)]
    while stack:
        primes,left=stack.pop()
        if len(primes)>=3:
            yield primes
        for p in odd:
            if primes[-1]<p and p-1<=left:
                stack.append((primes+(p,),left-p+1))

def families(primes):
    n=prod(primes)
    families={(): (0,1)}
    for d in range(6,R+1):
        if n%d or d in primes:
            continue
        new={}
        for f,(total,cover) in families.items():
            if total+d<=R and all(d%u for u in f):
                new[f+(d,)]=(total+d,cover*d)
        families.update(new)
    return {f for f,(total,c) in families.items() if total+sum(p-1 for p in primes[1:] if c%p)<=R}

def tsv(name,header,data):
    with (out/name).open('w',encoding='utf-8') as f:
        print(*header,sep='\t',file=f)
        for row in data:
            print(*row,sep='\t',file=f)

def vec(v):
    return ','.join(map(str,v)) or '-'

def histogram(rows):
    return ' '.join(f'{i}={x}' for i,x in sorted(Counter(rows).items()))

a=sorted(supports())
assert a==sorted(census.supports())
families_at={s:families(s) for s in a}
for s in a:
    test=[tuple(sorted(map(prod,f))) for f in census.activities(s)]
    assert len(set(test))==len(test) and set(test)==families_at[s],s
print('Prime supports',len(a),'by size',histogram(map(len,a)))
print('Support and activity pairs',sum(map(len,families_at.values())),'by size',
      histogram(len(s) for s in a for f in families_at[s]))
tsv('activities.tsv',('S','families','including_higher_support'),
    ((vec(s),len(families_at[s]),sum(any(sum(d%p==0 for p in s)>2 for d in f)
          for f in families_at[s])) for s in a))

rows=list(census.jobs())
assert len(rows)==len(set(rows))==1914
source=''.join(f'{i} {row}\n' for i,row in enumerate(rows)).encode()
digest=sha256(source).hexdigest()
assert digest=='48b42f30148ba7adaf9b691fed09de13a058cbf2e5df937991ccbe92c4104e80'
print('Original tuple listing SHA256',digest)
(out/'profiles.txt').write_bytes(source)
groups,cases=census.new_profiles.separate(rows)
active=dict(cases)
tags={i:'sq:'+name for name,ls in groups.items() for i in ls}
assert set(tags).isdisjoint(active) and set(tags)|set(active)==set(range(1914))
assert len(tags)==35 and len(active)==1879
for key,row in active.items():
    assert rows[key]==row
catalog=[]
for i,row in enumerate(rows):
    rank,m,k=row[:3]
    s=row[3:3+k]
    assert len(set(s))==k and s in families_at and rank==R
    assert m in {0,1,2,3,4,6}
    j=4+k
    edges=row[j:j+row[j-1]]
    assert tuple(sorted(edges)) in families_at[s]
    assert all(sum(d%p==0 for p in s)==2 for d in edges)
    assert sum(d%2 for d in edges)<=1
    j+=len(edges)
    packet=row[j:j+k]
    den=row[j+k]
    j+=k+1
    lower,h,b=row[j:j+k],row[j+k:j+2*k],row[j+2*k:]
    assert len(b)==1 and b[0] in (0,1)
    assert min(lower)>=1 and min(h)>=1
    assert all(x==0 or (p>=5 and (p-1)%x==0 and 3*x<p and p*x<=R and
           l==1 and prod(edges)%p and den%p) for p,x,l in zip(s,packet,lower))
    assert prod(p for p in s if p>=5 and den%p==0 and prod(edges)%p)==den
    catalog.append((i,k,m,vec(s),vec(edges),vec(packet),den,vec(lower),vec(h),b[0],
                    tags.get(i,'recursion')))
tsv('profiles.tsv',('id','k','m','S','edge_products','j','dense_product','exponents',
                   'digits','exact_flag','exclusion'),catalog)
print('Profiles by m',histogram(row[1] for row in rows))
print('Direct by m',histogram(rows[i][1] for i in tags))
print('Recursive by m',histogram(row[1] for row in active.values()))
print('Distinct preliminary prime sets',len({row[3:3+row[2]] for row in rows}))
totals=Counter((row[1],row[2],row[-1]=='recursion') for row in catalog)
tsv('families.tsv',('k','m','preliminary','direct','recursive'),
    ((k,m,totals[k,m,False]+totals[k,m,True],totals[k,m,False],totals[k,m,True])
     for k,m in sorted({(k,m) for k,m,b in totals})))
def inventory():
    for s in sorted({row[3:3+row[2]] for row in rows},key=lambda s:(len(s),s)):
        ids=[i for i,row in enumerate(rows) if row[3:3+row[2]]==s]
        counts=Counter(rows[i][1] for i in ids)
        yield (vec(s),len(s),len(ids),sum(i in tags for i in ids),sum(i in active for i in ids),
               *(counts[m] for m in (0,1,2,3,4,6)))
tsv('prime_sets.tsv',('S','k','preliminary','direct','recursive','m0','m1','m2','m3','m4','m6'),inventory())
replay=(src/'replay.txt').read_text()
assert replay.endswith('No square dimension at rank <= 74.\n')
for name,ids in groups.items():
    assert f'Theorem sq:{name} '+ ' '.join(map(str,ids)) in replay.splitlines()
pattern=r'^cutoff\s+(\d+)\s+jobs\s+(\d+)\s+GMP\s+(\d+)\s+nodes\s+(\d+)\s+intervals\s+(\d+)\s+rerun\s+(\d+)$'
stages=[tuple(map(int,m)) for m in re.findall(pattern,replay,re.M)]
assert len(stages)==13
totals=[]
for large,batch in ((True,stages[:7]),(False,stages[7:])):
    count=sum((row[2]>=6)==large for row in active.values())
    assert count==(482 if large else 1397)
    previous=0
    for cutoff,n,gmp,nodes,prefixes,rerun in batch:
        assert cutoff>previous and n==count and 0<=gmp<=n and nodes>=0
        assert 0<=rerun<=min(n,prefixes)
        assert (prefixes==0)==(rerun==0)
        previous,count=cutoff,rerun
    assert batch[-1][4:]==(0,0)
    totals.append((sum(x[3] for x in batch),sum(x[4] for x in batch)))
    print('Closed','6-7' if large else '3-5','prime profiles',batch[0][1],
          'nodes',totals[-1][0],'intermediate intervals',totals[-1][1])
print('Totals',sum(t[0] for t in totals),'nodes',
      sum(t[1] for t in totals),'intermediate intervals')
print('No unaccounted profiles or final intervals.')
