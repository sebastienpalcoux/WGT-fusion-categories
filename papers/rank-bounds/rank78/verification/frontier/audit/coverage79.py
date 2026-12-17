"""Check support and activity enumeration independently, catalog profiles and audit replay accounting.

From verification/frontier/audit, call with two positional arguments, the path to ../rank and an output directory.
This checks the enumeration under (sq:basicrank) and the profile crosswalk.
The mathematical implications of each exclusion require the accompanying proof.
"""
import sys
from collections import Counter
from hashlib import sha256
from math import isqrt,prod
from pathlib import Path
import re
assert __debug__ and len(sys.argv) in (3,4)
src,out=map(lambda p: Path(p).resolve(),sys.argv[1:3])
out.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(src))
import census
R=78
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
assert len(rows)==len(set(rows))
source=''.join(f'{i} {row}\n' for i,row in enumerate(rows)).encode()
digest=sha256(source).hexdigest()
print('Original tuple listing SHA256',digest)
(out/'profiles.txt').write_bytes(source)
groups,cases=census.late79.separate(rows)
active=dict(cases)
(out/'jobs.txt').write_bytes(''.join(f'{k} {job}\n' for k,job in cases).encode())
tags={i:'sq:'+name for name,ls in groups.items() for i in ls}
assert len(tags)==sum(len(group) for group in groups.values())
assert set(tags)<=set(range(len(rows)))
jobs=[]
related={}
index={r:k for k,r in cases}
assert list(active)==list(range(len(index))) and len(index)==len(cases)
for i,row in enumerate(rows):
    profile=census.late79.Profile(row)
    theorem=census.late79.theorem(profile)
    if i in tags:
        assert theorem and tags[i]=='sq:'+theorem
        continue
    assert not theorem
    part=census.late79.parts(profile)
    if part is None:part=(row,)
    assert part and len(part)==len(set(part))
    related[i]=[]
    for child in part:
        key=index[child]
        assert key in active and active[key]==child
        after=census.late79.Profile(child)
        start=profile.start
        end=start+len(profile.S)
        assert row[:start]==child[:start]
        if not all(y>=x for x,y in zip(profile.low,after.low)):
            assert census.smallm79.accepts(profile) and not after.exact
        if min(after.digit)<0:
            assert after.m==6 and not after.exact
            assert {p for p,y in zip(after.S,after.digit) if y<0}==after.sparse
            assert all(-p<y for p,y in zip(after.S,after.digit))
        # Exact six-hit blocks may repeat a lower digit already discharged
        # elsewhere. The covering interval for the whole family is checked
        # independently by partition79.py.
        assert all(y<0 or y>=x for x,y in zip(profile.digit,after.digit)),(i,row,child)
        assert after.exact>=profile.exact
        if row!=child:
            assert profile.m in (0,1,2,3,4,6,8)
        assert profile.exact==0 or row==child
        assert all(sum(e%p==0 for p in after.S)==2 for e in after.edges)
        assert sum(e%2 for e in after.edges)<=1
        jobs.append((key,i,len(part),vec(after.low),vec(after.digit),after.exact,int(row!=child)))
        related[i].append(key)
assert set(z[0] for z in jobs)==set(active)
assert len(tags)+len(related)==len(rows)
tsv('recursive.tsv',('job','preliminary','children','exponents','digits','exact_flag','refined'),jobs)
print('Direct profiles',len(tags),'recursive parents',len(related),
      'jobs',len(active),'children',len(jobs),'duplicate children',len(jobs)-len(active))
catalog=[]
for i,row in enumerate(rows):
    rank,m,k=row[:3]
    s=row[3:3+k]
    assert len(set(s))==k and s in families_at and rank==R
    assert m in {0,1,2,3,4,6,8}
    j=4+k
    edges=row[j:j+row[j-1]]
    assert tuple(sorted(edges)) in families_at[s]
    if any(sum(d%p==0 for p in s)>2 for d in edges):
        assert i in tags and edges==(30,)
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
print('Distinct recursive rows',len(set(active.values())))
print('Distinct preliminary prime sets',len({row[3:3+row[2]] for row in rows}))
totals=Counter((row[1],row[2],row[-1]=='recursion') for row in catalog)
tsv('families.tsv',('k','m','preliminary','direct','recursive'),
    ((k,m,totals[k,m,False]+totals[k,m,True],totals[k,m,False],totals[k,m,True])
     for k,m in sorted({(k,m) for k,m,b in totals})))
def inventory():
    for s in sorted({row[3:3+row[2]] for row in rows},key=lambda s:(len(s),s)):
        ids=[i for i,row in enumerate(rows) if row[3:3+row[2]]==s]
        counts=Counter(rows[i][1] for i in ids)
        yield (vec(s),len(s),len(ids),sum(i in tags for i in ids),sum(i in related for i in ids),
               *(counts[m] for m in (0,1,2,3,4,6,8)))
tsv('prime_sets.tsv',('S','k','preliminary','direct','recursive','m0','m1','m2','m3','m4','m6','m8'),inventory())
if sys.argv[3:]==['--profiles-only']:
    sys.exit(0)
path=Path(sys.argv[3]) if len(sys.argv)==4 else src/'replay.txt'
replay=path.read_text()
# The numbering and nominal tables are deliberately unchanged. These
# four jobs are covered analytically. No other parent can use them.
targets={1879:3066,1880:3067,2003:3272,2004:3273}
assert {i for i,x in related.items() if set(x)&set(targets)}==set(targets.values())
for key,i in targets.items():
    assert related[i]==[key] and active.pop(key)==rows[i]
    p=census.late79.Profile(rows[i])
    assert p.m==6 and p.S==(2,3,5,7,11,13) and p.J=={5:1,7:2,13:1}
    assert p.sparse=={11} and min(p.low[:2])>=2 and p.low[4]>=3
assert len(active)==2661 and set(active)|set(targets)==set(range(2665))
assert 'Additional exclusion sq:h7q78 profiles 3066 3067 3272 3273 jobs 1879 1880 2003 2004' in replay.splitlines()
assert 'Remaining jobs by number of distinct primes [(4, 509), (5, 1266), (6, 853), (7, 33)]' in replay.splitlines()
assert 'Signed lift 71280 remaining 7' in replay.splitlines()
assert 'Disjoint residues modulo 769 [166, 265, 281, 295, 474, 488, 504, 603] [100, 267, 405]' in replay.splitlines()
print('Additional exclusions',len(targets),'by sq:h7q78, remaining jobs',len(active))
print('Final direct profiles',len(tags)+4,'recursive parents',len(related)-4,'assignments',len(jobs)-4)

assert replay.endswith('No square dimension at rank <= 78.\n')
for name,ids in groups.items():
    assert f'Theorem sq:{name} '+ ' '.join(map(str,ids)) in replay.splitlines()
pattern=r'^cutoff\s+(\d+)\s+jobs\s+(\d+)\s+GMP\s+(\d+)\s+nodes\s+(\d+)\s+intervals\s+(\d+)\s+rerun\s+(\d+)$'
stages=[tuple(map(int,m)) for m in re.findall(pattern,replay,re.M)]
split=[i for i,v in enumerate(stages) if v[0]==3000]
assert len(split)==1
i=split[0]
totals=[]
for large,batch,steps in ((True,stages[:i],(300,8000,45000,350000,3000000,30000000,300000000)),
                          (False,stages[i:],(3000,28000,80000,350000,3000000,30000000,300000000))):
    assert batch and tuple(v[0] for v in batch)==steps[:len(batch)]
    count=sum((row[2]>=6)==large for row in active.values())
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
