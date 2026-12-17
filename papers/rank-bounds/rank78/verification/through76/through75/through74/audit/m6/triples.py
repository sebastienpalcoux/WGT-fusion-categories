"""Exact eight-odd checks, including projected 7^3 and the packet at 23."""
from itertools import product,combinations,combinations_with_replacement
from math import gcd,prod
from hits import center,signatures

def triples(S,extra,j=1):
    s7=343 in extra
    C=prod(S)*max(extra)
    packets=[(p,j if p==11 else 1) for p in S]
    odd=set()
    x=1
    while x<=(C+1)**2:
        for c,z in signatures(S,extra):
            d=x*c*z
            factors=[x,z]+[gcd(p,c) for p in S]
            if sum(i>1 for i in factors)<2:continue
            if any(d%p and 2*d<=p*max(factors) for p in S):continue
            if any(abs(center(d,p))**2>p-3 for p in S):continue
            if any(center(d*i,p)%i for p,i in packets):continue
            if s7 and center(d*(4-j),343)**2>392*(4-j):continue
            odd.update([d,-d])
        x*=3
    valid=set()
    for a,b in combinations_with_replacement(sorted(odd),2):
        c=-1-a-b
        if c not in odd or c<b:continue
        t=a,b,c
        if any(gcd(d,e)<=prod(p for p in S if d%p and e%p) for d,e in combinations(t,2)):continue
        if any(sum(center(d*i,p)**2 for d in t)>i*(p-i) for p,i in packets):continue
        if s7 and sum(center(d*(4-j),343)**2 for d in t)>(4-j)*(392-4+j):continue
        valid.add(t)
    print('Index at 11',j,'parameters',S,extra,len(odd),'signed terms, triples',sorted(valid))
    return valid

def verify():
    for j in (1,2):
        assert not triples((5,11),(1,7,343),j)
    T=triples((5,7,11,23),(1,))
    assert T=={(-805,-231,1035),(-1035,-231,1265)}
    for x in {v for t in T for v in t}:
        for a,b,c in combinations_with_replacement([t for t in T if x in t],3):
            odds=list(a+b+c)
            odds.remove(x);odds.remove(x)
            incidence=[abs(d) for d in odds if d%5]
            if max(incidence.count(v) for v in incidence)>=3:continue
            assert any(sum(center(v,q)**2 for v in odds)>q-1 for q in (5,7,11,23))
    T=triples((5,11),(1,7))
    assert {t for t in T if sum(d<0 for d in t)==2}=={(-891,-55,945)}
    # One odd 891 in each triple forces the shared position to be 891.
    assert (1-3*center(891,5)*(-891))%191==0
    print('All exact triple tests passed')

if __name__=='__main__':
    verify()
