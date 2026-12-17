"""Six fours with ordinary packets at 5, 7, 11 and 17."""
from itertools import product,combinations,combinations_with_replacement
from collections import defaultdict
from math import gcd,prod
from more import period,legitimate
from pairs import centered,exponent_pairs,shift_candidates

P=(5,7,11,17)
C=prod(P)
L=period(240)
assert L%(16*27*C)==0
H=16*27*C
def k(d,p):return centered(-d,p)
def pair(x,y):
    g=gcd(x,y,H)
    return g%16==0 or g%27==0 or 2*g>prod(p for p in P if x%p and y%p)
base=(561,595,595,595,1155,1155,1155)
def terms():
    pool=defaultdict(list)
    cap={p:p-1-sum(k(d,p)**2 for d in base)for p in P}
    for (a,b),c in product(exponent_pairs(240,1),(1,7,11,17,77,119,187,1309)):
        if not legitimate(a,b,c,P,(1,1,1,1)):continue
        d=2**a*3**b*c%L
        if any(k(d,p)**2>min(p-3,cap[p]) for p in P):continue
        if any(not pair(q,d)for q in (561,595,1155)):continue
        x=k(d,5)*d%L
        # Use every representation of a signed residue.
        pool[x].append((a,b,c,k(d,5)))
    assert (len(pool),sum(u%4==2 for u in pool))==(58716,397)
    return pool

def extensions():
    pool=terms()
    # Match the signed sums first modulo 12C, then modulo L.
    mod=12*C
    groups=defaultdict(list)
    special=defaultdict(list)
    for v in pool:
        groups[v%mod].append(v)
        if v%4==2:
            special[v%mod].append(v)
    rows=set()
    for h,T in special.items():
        for t,U in groups.items():
            r=(562-h-t)%mod
            if r<t or r not in groups:
                continue
            if gcd(h,t,r,561)!=1:
                continue
            if any(sum(k(d,p)**2 for d in base+(h,t,r))>p-1 for p in P):
                continue
            if any(sum(k(d,p) for d in (-561,h,t,r))!=-1 for p in P[1:]):
                continue
            for u,v in product(T,U):
                w=(562-u-v)%L
                if w not in pool:
                    continue
                R=tuple(sorted((u,v,w)))
                if any(not pair(x,y)for x,y in combinations(R,2)):
                    continue
                if len(set(R))==3 and not any(sum(S)==1 for S in product(
                        *({w[3] for w in pool[d]} for d in R))):
                    continue
                rows.add(R)
    assert len(rows)==2
    assert all(len(pool[x])==1 for row in rows for x in row)
    assert {tuple(sorted(centered(d,L)for d in R))for R in rows}=={
        (-1496,154,1904),(-1496,714,1344)}
    assert pool[-1496%L]==[(3,0,187,-1)]

def solve(Q,n=None):
    D=[1]
    C=prod(Q)
    for p in Q:D+=[p*x for x in D]
    J=[1]*len(Q)
    def allowed(a,b,c):
        return legitimate(a,b,c,Q,J) and all(centered(-(2**a*3**b*c),p)**2<=p-3 for p in Q)
    def budget(T):
        return all(sum(centered(d,p)**2 for d in T)<=p-1 for p in Q)
    def hit(x,y,M=0):
        g=gcd(x,y,M)
        return g>1 and (M and (g%16==0 or g%27==0) or g>prod(p for p in Q if x%p and y%p))
    odds=set()
    b=0
    while 3**b<=(1+C)**2:
        for c in D:
            if allowed(0,b,c):
                d=3**b*c
                odds.update((d,-d))
        b+=1
    T=set()
    for x,y in combinations_with_replacement(sorted(odds),2):
        z=-1-x-y
        if z<y or z not in odds:continue
        R=x,y,z
        if budget(R) and all(hit(u,v) for u,v in combinations(R,2)):T.add(R)
    assert T=={(-595,-561,1155)}
    L=period(n)
    assert L%(16*27*C)==0
    odd,even=set(),set()
    for (a,b),c in product(exponent_pairs(n),D):
        if a and b and c==C:continue
        if not allowed(a,b,c):continue
        d=2**a*3**b*c%L
        for x in (d,-d):
            if a:even.add(x%L)
            elif centered(-x,5)>=0:odd.add(x%L)
    assert (len(odd),len(even))==(1847,310844)
    bits={x:sum((centered(-x,p)%2)<<i for i,p in enumerate(Q))for x in odd}
    target=(1<<len(Q))-1
    possible=shift_candidates(odd,even,L)
    out=[]
    for x in odd:
        if x%5==0:continue
        for y in odd:
            if y%5 and y<x:continue
            if not hit(x,y,L):continue
            for z in possible(x,y):
                if z<y or bits[z]!=target^bits[x]^bits[y]:continue
                h=-(1+x+y+z)//2
                for t in (h,h+L//2):
                    a=(x+t)%L
                    if a not in even:continue
                    b=(y+t)%L
                    if b not in even:continue
                    c=(z+t)%L
                    if c not in even:continue
                    R=x,y,z,a,b,c
                    if not budget(R) or not all(hit(u,v,L)for u,v in combinations(R,2)):continue
                    out.append(tuple(centered(u,L)for u in R))
    assert not out

def verify():
    solve(P,240)
    extensions()
    print("Four packets ending at 17   odd triple 1   five-extensions 2   six-position rows 0")

if __name__=='__main__':
    verify()
