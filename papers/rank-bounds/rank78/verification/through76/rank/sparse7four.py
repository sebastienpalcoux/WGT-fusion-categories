"""Four fours, two packets and simple activity at seven."""
from itertools import product,combinations,combinations_with_replacement
from math import gcd,prod,isqrt
from pairs import centered,exponent_pairs
from more import period
Q=(5,13)
C=65
P=343
R=isqrt(P+P//7-1)
def k(x,p):return centered(-x,p)
def valid(i,u,c,h,exact):
    parts=[p for p in Q if c%p==0]
    if i:parts.append(2**i)
    if u:parts.append(3**u)
    if h>1:parts.append(h)
    if len(parts)<2:return False
    d=prod(parts)
    if abs(k(d,5))>1 or abs(k(d,13))>3:return False
    if any(2*d<=p*max(parts) for p in Q if d%p):return False
    if h<P:
        if (not i or not u) and 2*c*h<=49:return False
        if exact or (i<4 and u<3):
            if d<P-R or abs(k(d,P))>R or 2*d<=49*max(parts):return False
        elif h==7 and 7*abs(k(d//7,7))>R:return False
    return True
def oddtriple():
    odd=set()
    for u,c,h in product(range(28),[1,5,13,65],(1,7,P)):
        assert 3**28>(1+C*P)**2
        if 3**u>(1+C*P)**2 or not valid(0,u,c,h,True):continue
        x=3**u*c*h
        odd.update((-x,x))
    rows=set()
    for a,b in combinations_with_replacement(sorted(odd),2):
        c=-(1+a+b)
        if c<b or c not in odd:continue
        D=(a,b,c)
        if any(gcd(x,y)==1 for x,y in combinations(D,2)):continue
        if any(sum(k(x,p)**2 for x in D)>p-1 for p in (5,13)):continue
        if sum(k(x,P)**2 for x in D)>P+P//7-1:continue
        rows.add(D)
    assert not rows
    return len(odd)
def test(n=60):
    L=period(n)
    H=16*27*65*7
    assert L%H==0
    odd=set();ev=set()
    for (i,u),c,h in product(exponent_pairs(n),[1,5,13,65],(1,7,P)):
        if not valid(i,u,c,h,False):continue
        d=2**i*3**u*c*h
        for x in (d,-d):
            (ev if i else odd).add(x%L)
    print("Modulo",L,"odd and even lists",len(odd),len(ev),flush=True)
    eq=set()
    for x in odd:
        for y in odd:
            if gcd(x,y,H)>1:
                eq.add((x-y)%L)
    count=0
    for z in odd:
        for e in ev:
            f=(-1-z-e)%L
            if f<e or f not in ev:continue
            count+=(e-f)%L in eq
    assert not count and (len(odd),len(ev))==(574,48460)


def verify():
    crt = [(a,b,s) for a,b,s in product(range(12),range(12),(-1,1))
           if (2**a*3**b*65+s)%7==0 and
           all((2**a*3**b*(65//p)*P+s)%p==0 for p in Q)]
    assert crt == [(10,8,-1)]
    assert oddtriple() == 100
    test()
    print("Single seven and packets 5,13   odd exact list 100   pattern pairs 0")

if __name__=='__main__':
    verify()
