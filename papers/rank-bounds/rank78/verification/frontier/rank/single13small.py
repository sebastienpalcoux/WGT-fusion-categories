"""One four with packets of indices 1,2 at five,seven and a sparse thirteen."""
from math import gcd
from pairs import centered
from itertools import product
from collections import defaultdict,Counter

def verify():
    n,p = 60,13
    signs = (-1,1)
    L = 16*9*p*gcd(*(x**n-1 for x in (2,3,p)))
    assert L == 6814407600 and L % 35 == 0
    assert all(pow(q,h+n,L)==pow(q,h,L) for q,h in ((2,4),(3,2),(p,1)))

    def valid(x):
        return abs(centered(x,5)) <= 1 and abs(centered(x,7)) != 2
    coeff = 1,5,7,35
    even = set()
    for c,s,i,u in product(coeff,signs,range(2,64),range(1,62)):
        x = s*c*pow(2,i,L)*pow(3,u,L)%L
        if (1+2*x)%p or not valid(x):
            continue
        if i<4 and 2*c*2**i<=169:
            continue
        if u<2 and 2*c*3**u<=169:
            continue
        even.add(2*x%L)
    assert len(even)==1510

    hits = set()
    for a in range(2,62):
        P,h = pow(p,2*a-1,L),pow(p,a-1,L)
        A = {s*c*P%L for c,s in product((5,7,35),signs) if valid(s*c*P)}
        full = {s*c*P*pow(3,u,L)%L for c,s,u in product(coeff,signs,range(62))
                if (c>1 or u) and valid(s*c*P*pow(3,u,L))}
        partial = set()
        for c,s,u in product((7,35),signs,range(1,62)):
            x = s*c*pow(3,u,L)
            if abs(centered(x,p)) > 3 or (u==1 and 6*c<=169):
                continue
            if valid(x*h):
                partial.add(x*h%L)
        pairs = defaultdict(list)
        for x,e in product(A,even):
            if gcd(e,x,35)>1:
                pairs[(-1-x-e)%L].append((x,e))
        for y,z in product(full|partial,partial):
            for x,e in pairs.get((y+z)%L,()):
                hits.add((a,x,y,z,e))
    assert Counter((x%7,y%7,z%7,e%7) for a,x,y,z,e in hits) == {
            (0,0,0,6):8,(0,4,0,2):4,(0,1,0,5):6,(0,6,0,0):27}

    possible = set()
    for s,i,w,c in product(signs,range(2,64),range(1,62),(1,5)):
        y = s*pow(2,i,L)*pow(3,w,L)*c%L
        if (y-1)%13 == 0:
            possible.add(y)
    for a,x,y,z,e in hits:
        if y%7 not in (1,6):
            continue
        assert y%3==0
        b = y if y%7==6 else (-y)%L
        P = pow(13,2*a-1,L)
        for s,j,d in product(signs,range(1,64),(1,5)):
            Z = s*pow(2,j,L)*P*d%L
            Y = (1-b-Z)%L
            if (Z%7,Y%7) in ((6,3),(3,6)):
                assert Y not in possible
    print("One four, isolated thirteen, doubled seven   rows 45   fixed 33   completions 0")

if __name__=="__main__":
    verify()
