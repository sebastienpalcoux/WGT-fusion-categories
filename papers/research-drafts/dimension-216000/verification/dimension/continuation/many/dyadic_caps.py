"""Supplementary degree tests for the compressed matrix with n=4.
The seven base bounds use check_dyadic.cpp from the manuscript.
"""
from itertools import product
from math import prod

caps = (33075,55125,27225,38025,65025,53361,74529)

def prime_caps(n):
    result={}
    d=2
    while n>1:
        if n%d==0:
            result[d]=[d]
            n//=d
            while n%d==0:
                result[d].append(result[d][-1]*d)
                n//=d
        d+=1
    return result

def triples(N):
    powers=prime_caps(N)
    assert len(powers)==3 and 3 in powers
    choices=[]
    for p in powers:
        choices.append([s*prod(z) for z in product(*(v for q,v in powers.items() if q!=p))
                         for s in (-1,1)])
    for triple in product(*choices):
        if sum(triple)!=-1: continue
        def two_odd(z):
            return sum(z%p==0 for p in powers)>=2
        assert all((1+a)%4!=0 or not two_odd((1+a)//4) for a in triple)
        survive=all(a%4==1 for a in triple)
        if survive:
            # Last omission q is unique in the neutral set. Transport
            # and fixed avoidance give 2*smallest prime power > q.
            q=max(powers)
            x=abs(triple[-1])
            smallest=min(v[-1] for v in prime_caps(x).values())
            assert 2*smallest<=q
        yield triple,survive

if __name__=='__main__':
    for N in caps:
        t=list(triples(N))
        print(N,len(t),[v for v,b in t if b])
