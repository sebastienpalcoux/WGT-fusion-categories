"""Four fours and packet primes 5,7,11,17 with seven-index one or two."""
from four17 import P,C,L,H,k
from itertools import product,combinations,combinations_with_replacement
from math import gcd,prod
from more import legitimate
from pairs import centered,exponent_pairs
from collections import defaultdict

Q=(5,11,17)
D=[1]
for p in P:
    D += [p*d for d in D]
D5=[c for c in D if c%5]

def k7(d,j):
    return centered(-j*d,7)

def valid(a,b,c,j=1):
    S=P if j==1 else Q
    if not legitimate(a,b,c,S,(1,)*len(S)):return False
    d=2**a*3**b*c
    return abs(k7(d,j))<=2 and all(k(d,p)**2<=p-3 for p in Q)

def pair(x,y,strict=True):
    g=gcd(x,y,H)
    pr=prod(p for p in P if x%p and y%p)
    return g%16==0 or g%27==0 or (g if strict else 2*g)>pr

def budget(row,j=1):
    return (all(sum(k(x,p)**2 for x in row)<=p-1 for p in Q) and
            sum(k7(x,j)**2 for x in row)<=j*(7-j))

def alpha3():
    pairs=[(a,b,s)for a,b,s in product(range(1,241),range(1,241),(-1,1))
           if all((2**a*3**b*(C//p)*(2 if p==7 else 1)+s)%p==0 for p in P)]
    assert len(pairs)==60
    assert {(a%4,(2*a+b)%240,s)for a,b,s in pairs}=={(3,45,1)}
    choices=[2**a*3**b*c for a,b,c in product(range(4),range(37),D5) if valid(a,b,c,2)]
    assert len(choices)==221
    def ok(x,y):
        return 2*gcd(x,y)>prod(p for p in P if x%p and y%p and (p!=7 or x!=y))
    buckets=defaultdict(list)
    for x,y in combinations_with_replacement(choices,2):
        if ok(x,y):
            buckets[k(x,5)*x+k(y,5)*y].append((x,y))
    for t,X in buckets.items():
        for U,V in product(X,buckets.get(1-t,())):
            R=U+V
            if gcd(*R)>1 or not budget(R,2):continue
            if sum(k(x,5)*k7(x,2) for x in R)!=-2:continue
            if any(sum(k(x,5)*k(x,p) for x in R)!=-1 for p in (11,17)):continue
            if any(not ok(x,y) for x,y in product(U,V)):continue
            if len(set(R))==4 and sum(k(x,5) for x in R):continue
            raise AssertionError(R)

def triple2():
    odd=set()
    assert 3**16>(1+C)**2
    for b,c in product(range(16),D):
        d=3**b*c
        if valid(0,b,c,2) and k7(d,2)%2==0:odd.update((d,-d))
    out=set()
    for x,y in product(odd,repeat=2):
        z=-1-x-y
        if z not in odd:continue
        R=x,y,z
        if budget(R,2) and all(pair(a,b)for a,b in combinations(R,2)):
            out.add(tuple(sorted(R)))
    assert len(odd)==110 and out=={(-595,-561,1155)}

def t4(j):
    odd,even,bad3=set(),set(),set()
    for (a,b),c in product(exponent_pairs(240),D):
        if a and b and c==C:continue
        if not valid(a,b,c,j):continue
        d=2**a*3**b*c%L
        if j==2 and a and k7(d,j)%2:continue
        (even if a else odd).update((d,L-d))
        if b<=3:bad3.update((d,L-d))
    efree=[e for e in even if e%3]
    lengths=len(odd),len(even),len(efree)
    assert lengths==((2182,310844,6552) if j==1 else (2182,236726,5300))
    S=P if j==1 else Q
    B={x:sum((k(x,p)%2)<<i for i,p in enumerate(S)) for x in odd}
    target=(1<<len(S))-1
    need=defaultdict(list)
    for z in odd:
        if j==2 and k7(z,j)%2:continue
        for e in efree if z%3==0 else even:
            f=(-1-z-e)%L
            if f not in even:continue
            R=z,e,f
            if not budget(R,j) or not all(pair(a,b) for a,b in combinations(R,2)):continue
            need[(e-f)%L,target^B[z]].append(R)
    assert sum(map(len,need.values()))==(121 if j==1 else 88)
    out=set()
    moving={x for x in odd if j==2 and k7(x,2)%2}
    for x,y in product(odd,repeat=2):
        if (x in moving or y in moving) and y!=L-x:continue
        for z,e,f in need.get(((x-y)%L,B[x]^B[y]),()):
            R=x,y,z,e,f
            if not budget(R,j):continue
            if x in moving:
                if k7(z,2):continue
            else:
                if j==2 and sum(k7(v,2)!=0 for v in (x,y,z))!=1:continue
                if not pair(x,y,x not in (y,L-y)):continue
            if not all(pair(a,b)for a,b in product((x,y),(z,e,f))):continue
            out.add(R)
    assert len(out)==8
    assert all(z==L-595 and e not in bad3 and f not in bad3 for x,y,z,e,f in out)
    return out


def t8():
    base=(561,595,1155)
    pool=defaultdict(set)
    for (a,b),c in product(exponent_pairs(240),(1,7,11,17,77,119,187,1309)):
        if not valid(a,b,c):continue
        d=2**a*3**b*c%L
        if not budget(base+(d,)):continue
        if not all(pair(d,y,strict=a==0)for y in base):continue
        pool[k(d,5)*d%L].add((a,b,c,k(d,5)))
    assert (len(pool),sum(d%2 for d in pool))==(59030,314)
    rows=set()
    special=defaultdict(list)
    groups=defaultdict(list)
    mod=12*C
    for x in pool:
        groups[x%mod].append(x)
        if x%4:special[x%mod].append(x)
    for h,T in special.items():
        for t,U in groups.items():
            r=(562-h-t)%mod
            if r<t or r not in groups:continue
            if gcd(h,t,r,561)!=1:continue
            if not budget(base+(h,t,r)):continue
            if any(sum(k(d,p)for d in (-561,h,t,r))!=-1 for p in P[1:]):continue
            for u,v in product(T,U):
                w=(562-u-v)%L
                if w not in pool:continue
                R=tuple(sorted((u,v,w)))
                if not all(pair(x,y,strict=False) for x,y in combinations(R,2)):continue
                if len(set((-561%L,*R)))==4 and not any(sum(S)==1 for S in product(
                        *({info[3] for info in pool[d]}for d in R))):
                    continue
                rows.add(R)
    assert {tuple(sorted(centered(d,L) for d in R)) for R in rows}=={
        (-1496,154,1904),(-1496,714,1344)}
    assert pool[L-1496]=={(3,0,187,-1)}

def verify():
    alpha3()
    triple2()
    t8()
    assert t4(1)==t4(2)
    print("Four packet primes ending at 17, m=4   two triple extensions and eight shifts excluded")

if __name__=='__main__':verify()
