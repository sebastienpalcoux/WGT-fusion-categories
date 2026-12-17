"""Short single-digit powers with a doubled seven."""
from itertools import product, combinations
from math import gcd, isqrt
from collections import defaultdict
from more import period
from pairs import exponent_pairs, centered

def test(a,b,n=36):
    P,Q=5**(2*a-1),13**(2*b-1)
    U,V=5**a,13**b
    L=period(n)
    assert L%(5*7*13)==0
    lists=defaultdict(list)
    for (r,s),u,v in product(exponent_pairs(n),[5**h for h in range(a)]+[P],[13**h for h in range(b)]+[Q]):
        d=(2**r)*(3**s)*u*v
        parts=[x for x in (2**r,3**s,u,v) if x>1]
        if len(parts) not in (2,3):continue
        if 2*d<=7*max(parts):continue
        k=centered(-2*d,7)
        if abs(k)>2:continue
        if not r and abs(k)==1:continue
        if (not r or not s) and (u<P and 2*u*v<=U or v<Q and 2*u*v<=V):continue
        if r<4 and s<3:
            if d<max(P-isqrt(P+P//5-1),Q-isqrt(Q+Q//13-1)):continue
            if any(centered(d,X)**2>X+X//p-1 for X,p in ((P,5),(Q,13))):continue
        D=(k//abs(k))*d%L
        lists[(not not r,abs(k))].append(D)
    A,B,C=map(lambda z:set(lists[z]),((False,2),(True,2),(True,1)))
    for x,y in product(A,B):
        z=(1-x-y)%L
        if z not in C:continue
        if min(gcd(h,g,L) for h,g in combinations((x,y,z),2))<4:continue
        assert gcd(x,y,z,L)>1
    return a,b,len(A),len(B),len(C)

def verify():
    assert 5**10>14*13**5 and 13**6>14*5**7
    profiles=[test(a,b) for a,b in product(range(2,10),range(2,6))
              if (a<=4 or b<=3) and 5**a<14*13**(2*b-1) and 13**b<14*5**(2*a-1)]
    print("Single sparse five and thirteen, doubled seven", profiles)

if __name__=="__main__":
    verify()
