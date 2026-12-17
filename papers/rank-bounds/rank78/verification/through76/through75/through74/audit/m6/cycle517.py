"""Independent check of the seven packet test with 5 sparse and 17 complete.

No period is supplied to the enumeration. Stop at the first repeated
prime-power residue. Each of the predicates is determined by the
saturated parts (up through 16 and 81) and the exact 5,17 parts.
"""
from itertools import product
from math import gcd, prod, isqrt
from collections import Counter

L = 28793274137606160
assert L == 16*81*gcd(2**144-1,3**144-1)
assert L % (16*81*5*7*17) == 0


def cycle(p, top):
    orbit = {}
    r = 1
    while r not in orbit:
        orbit[r] = gcd(top,r)
        r = p*r%L
    print('Power',p,'first repeated index',list(orbit).index(r),'size',len(orbit))
    return orbit.items()


def sign17(x):
    return (8-x)%17-8


def sieve(a,A,B):
    P = 5**(2*a-1)
    thr = P+P//5-1
    fiveparts = (1,5,P) if a==2 else (1,5,25,P)
    rows = [set(),set(),set()]
    for (r,u),(s,v),f,t in product(A,B,fiveparts,(1,17)):
        # u=min(2-part,16) and v=min(3-part,81).
        parts = [part for part in (u,v,f,t) if part>1]
        if len(parts)<2 or len(parts)>3:
            continue
        d = r*s*f*t % L
        if t==1 and abs(sign17(d))>3:
            continue
        # Omitting 7, and also 17 if t=1. Saturating a factor at
        # 16 or 81 never affects the truth of this inequality.
        if 2*prod(parts) <= max(parts)*(17 if t==1 else 7):
            continue
        if min(u,v)==1 and f<P and 2*f*t<=5**a:
            continue
        if u<16 and v<27:
            exact = u*v*f*t
            if exact+isqrt(thr)<P or min(exact%P,(-exact)%P)**2>thr:
                continue
        # Fixed degrees have x=-1 modulo 7, the moving degree 2z=-1.
        for signed in (d,-d):
            if signed%7==6:
                rows[int(u>1)].add(signed%L)
            elif u>1 and signed%7==3:
                rows[2].add(signed%L)
    X,Y,Z = rows
    counts = Counter()
    for x in X:
        for y in Y:
            z = (1-x-y)%L
            if z in Z:
                counts['sum'] += 1
                if min(gcd(x,y,L),gcd(y,z,L),gcd(x,z,L))>3:
                    counts['sum,gcd'] += 1
                    if sign17(x)+sign17(y)+sign17(z)==-1:
                        counts['all'] += 1
    print('a',a,'lists',len(X),len(Y),len(Z),'matches',counts['sum'],counts['sum,gcd'],counts['all'])
    assert counts['all']==0
    assert tuple(map(len,rows)) == {2:(164,12255,12257),3:(164,14949,14950)}[a]


def verify():
    A,B = cycle(2,16),cycle(3,81)
    for a in (2,3):
        sieve(a,A,B)


if __name__=='__main__':
    verify()
