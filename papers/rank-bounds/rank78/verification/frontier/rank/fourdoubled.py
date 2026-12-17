"""A doubled seven with ordinary packets at 5, 11 and 13."""
from collections import Counter
from itertools import combinations,product
from math import gcd,prod
from more import period,legitimate
from pairs import centered,exponent_pairs

Q=(5,11,13)
C=prod(Q)
L=period(60)
H=16*27*7*C
assert L%H==0


def k(d,p):
    return centered(-d,p)


def pair(x,y):
    g=gcd(x,y,H)
    bound=prod(p for p in Q+(7,) if x%p and y%p)
    return g%16==0 or g%27==0 or 2*g>bound


def seven(t):
    divisors=[c for c in range(1,C+1) if not C%c]
    for (a,b),c in product(exponent_pairs(60),divisors):
        d=2**a*3**b*c
        if abs(k(t*d,7))!=1 or not legitimate(a,b,c,Q,(1,1,1)):
            continue
        if 2*d<=7*max(2**a,3**b,*(gcd(c,p) for p in Q)):
            continue
        if any(k(d,p)**2>p-3 or t*k(d,p)**2>p-1 for p in Q):
            continue
        yield k(t*d,7)*d%L


def triples():
    A=set(seven(2))
    B=set(seven(1))
    odd=[y for y in B if y%2]
    assert (len(A),len(B),len(odd))==(3900,4341,63)
    rows=set()
    for x in A:
        for y in (B if x%2 else odd):
            z=(1-x-y)%L
            if z not in B:
                continue
            R=x,min(y,z),max(y,z)
            if R in rows or gcd(x,y,z,6*C)!=1:
                continue
            if not all(pair(u,v) for u,v in combinations(R,2)):
                continue
            if any(sum(k(d,p) for d in R)!=-1 or
                   sum(k(d,p)**2 for d in (x,)+R)>p-1 for p in Q):
                continue
            if sum(d%5!=0 for d in R)!=1:
                continue
            rows.add(R)
    assert {tuple(centered(x,L) for x in R) for R in rows}=={
        (2145,2555403136,-2555405280),(-5940,6656,-715)}
    return rows


def extensions(R):
    assert R[1]%5 and not R[1]%2 and R[0]%5==R[2]%5==0
    X=-R[1]%L
    choices=set()
    for (a,b),c in product(exponent_pairs(60),(7,77,91,1001)):
        d=2**a*3**b*c
        if not legitimate(a,b,c,Q,(1,1,1)):
            continue
        if any(k(d,p)**2>p-3 for p in Q):
            continue
        choices.add(k(d,5)*d%L)
    terms={u for u in choices if all(pair(h,u) for h in R)}
    out=set()
    for x in (x for x in terms if x%2):
        for y in terms:
            z=(1-X-x-y)%L
            if z not in terms or z<y:
                continue
            V=tuple(sorted((x,y,z)))
            if V in out or gcd(*V,X,H)!=1:
                continue
            if any(not pair(a,b) for a,b in combinations(V,2)):
                continue
            if any(sum(k(d,p) for d in (X,)+V)!=-1 or
                   sum(k(d,p)**2 for d in R+(R[0],)+V)>p-1 for p in (11,13)):
                continue
            out.add(V)
    if R[1]==2555403136:
        assert len(terms)==4335 and not out
    else:
        assert len(terms)==4245 and len(out)==3
    return [(X,)+V for V in out]


def lifted(rows):
    W=2*period(360)
    assert W%L==0 and 32*(2**360-1)%W==27*(3**360-1)%W==0
    options={x:[] for row in rows for x in row}
    for (a,b),c in product(exponent_pairs(60),(1,7,11,13,77,91,143,1001)):
        d=2**a*3**b*c
        if abs(k(d,5))!=1:
            continue
        x=k(d,5)*d%L
        if x in options:
            options[x].append((a,b,c*k(d,5)))
    assert all(len(v)==1 for v in options.values())
    lifts={}
    for x,((a,b,c),) in options.items():
        A=[a] if a<4 else range(a,365,60 if b else 180)
        B=[b] if b<3 else range(b,363,60)
        lifts[x]={2**u*3**v*c%W for u,v in product(A,B)}
        assert all(z%L==x for z in lifts[x])
    keep=[]
    for R in rows:
        X,Y,Z,T=(lifts[x] for x in R)
        if any((1-u-v-w)%W in T for u,v,w in product(X,Y,Z)):
            keep.append(R)
    V,=keep
    assert tuple(centered(x,L) for x in V)==(-6656,924,9009,-3276)
    assert all(options[x][0][0]<4 and options[x][0][1]<3 for x in V[1:])


def verify():
    rows=[V for R in triples() for V in extensions(R)]
    lifted(rows)
    A={a for a,b,s in product(range(2,62),range(2,62),(-1,1))
       if all((j*2**a*3**b*(5005//p)+s)%p==0
              for p,j in zip((5,7,11,13),(1,2,1,1)))}
    assert A=={7,19,31,43,55}
    print("Four packets with doubled seven   triples 2   extensions 3   lifts 1   survivors 0")


if __name__=='__main__':
    verify()
