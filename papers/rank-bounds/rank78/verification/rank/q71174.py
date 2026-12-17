"""Signed degree tests at seven, eleven and thirteen."""
from collections import defaultdict
from itertools import product,combinations
from math import gcd,prod
from more import legitimate,period
from pairs import centered,exponent_pairs

P=(7,11,13)
C=1001
L=period(60)
H=16*27*C
assert L%H==0

def k(d,p):
    return centered(-d,p)

Q=(11,13)
D=[1]
for p in P:
    D += [p*d for d in D]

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

def triple(j):
    odd=set()
    assert 3**16>(1+C)**2
    for b,c in product(range(16),D):
        d=3**b*c
        if valid(0,b,c,j) and (j==1 or k7(d,2)%2==0):odd.update((d,-d))
    out=set()
    for x,y in product(odd,repeat=2):
        z=-1-x-y
        if z not in odd:continue
        R=x,y,z
        if budget(R,j) and all(pair(a,b)for a,b in combinations(R,2)):
            out.add(tuple(sorted(R)))
    assert len(odd)==(98 if j==1 else 84) and not out

def t4(j):
    odd,even=set(),set()
    for (a,b),c in product(exponent_pairs(60),D):
        if a and b and c==C:continue
        if not valid(a,b,c,j):continue
        d=2**a*3**b*c%L
        if j==2 and a and k7(d,j)%2:continue
        (even if a else odd).update((d,L-d))
    efree=[e for e in even if e%3]
    lengths=len(odd),len(even),len(efree)
    assert lengths==((392,20644,1168) if j==1 else (432,15004,938))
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
    assert sum(map(len,need.values()))==(39 if j==1 else 18)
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
    assert {tuple(centered(t,L) for t in R) for R in out}=={
        (351,-1001,2079,-364,-1716),(1001,-351,2079,-364,-1716)}
    return out

def verify():
    coeff=[(a,b,s) for a,b,s in product(range(60),range(60),(-1,1))
           if all((2**a*3**b*(C//p)*(2 if p==7 else 1)+s)%p==0 for p in P)]
    assert len(coeff)==10 and all(a%12==6 for a,b,s in coeff)
    for j in (1,2):
        triple(j)
        t4(j)
    signs=defaultdict(set)
    for (a,b),c,g in product(exponent_pairs(60),D,(-1,1)):
        d=centered(2**a*3**b*c*g,L)
        if abs(d) in (351,1001,2079,364,1716):
            signs[abs(d)].add(g*(1 if d>0 else -1))
    assert signs=={d:{1} for d in (351,1001,2079,364,1716)}
    print("Ordinary or doubled seven beside 11,13   two signed pairs for each index")

if __name__=="__main__":
    verify()
