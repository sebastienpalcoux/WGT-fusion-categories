"""Simpler independent superset of the search in small517.

Only the absolute degree and centered residue inequalities are enforced
at small terms. Every scalar product at 17, all two-term comparisons at
5, and every individual support and gcd check before joining are omitted.
The residue sets are built by saturation until each power cycle closes.
"""
from itertools import product
from math import gcd

L = 16*81*gcd(2**144-1,3**144-1)
assert L % (16*81*5*7*17) == 0


def orbit(p):
    vals=[]
    seen=set()
    value=1
    while value not in seen:
        vals.append(value)
        seen.add(value)
        value=p*value % L
    print(p, 'preperiod', vals.index(value), 'period', len(vals)-vals.index(value))
    return vals


def test(a,powers2,powers3):
    P = 5**(2*a-1)
    thr = P+P//5-1
    X,Y,Z = set(),set(),set()
    for r,s,f,t in product(powers2,powers3,([1,5,P] if a==2 else [1,5,25,P]),(1,17)):
        d=r*s*f*t
        # Since 16*81 divides L, the powers are exact in this range.
        if r%16 and s%27:
            assert r in (1,2,4,8) and s in (1,3,9)
            if d<P and (P-d)**2>thr:
                continue
            if min(d%P,(-d)%P)**2>thr:
                continue
        for v in (d%L, (-d)%L):
            if v%7==6:
                (X if v%2 else Y).add(v)
            elif v%7==3 and not v%2:
                Z.add(v)
    sums, survivors = 0,0
    for x in X:
        for y in Y:
            z=(1-x-y)%L
            if z in Z:
                sums += 1
                assert gcd(x,y,z,L)==1
                if min(gcd(x,y,L),gcd(x,z,L),gcd(y,z,L))>3:
                    survivors += 1
                    print('candidate',x,y,z)
    print('a',a,'lists',len(X),len(Y),len(Z),'matched sums',sums,'survivors',survivors)
    assert survivors==0


def verify():
    A,B = orbit(2),orbit(3)
    for a in (2,3):
        test(a,A,B)


if __name__=='__main__':
    verify()
