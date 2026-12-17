"""Odd four-prime obstruction, exact square 11 and two free exponents.
For each cap r**c on the r-part of the degrees, test all prime pairs
q<t allowed by the two-label contact. No size bound on either exponent.
"""
from odd_square import primes_upto
from unbounded import val, sign
from itertools import combinations
from math import gcd


def possible(r,c,q,t,n):
    # Every s-part shown on a two-prime support exceeds p/2, p=11.
    hs=[r**i for i in range(2 if r<=5 else 1,c+1)]
    Q=q**n-1
    T=t**n-1
    a=val(T,q)
    b=val(Q,t)
    L=gcd(Q,T)*q**a*t**b
    assert L%11==0
    def powers(s,u):
        low=2 if s<=5 else 1
        stop=n+max(low,u)
        assert pow(s,stop,L)==pow(s,stop-n,L)
        return [pow(s,i,L) for i in range(low,stop)]
    X=powers(q,a)
    Y=powers(t,b)
    def options(grid,moving):
        for h in hs:
            for x in grid:
                y=sign(11,x*h*(1+moving))
                if y:
                    yield y*x*h*(2-moving)%L
    for j in range(3):
        A=list(options(X,j==0))
        B=list(options(Y,j==1))
        if not A or not B:
            continue
        needed={(1-u-v)%L for u in A for v in B}
        for x in X:
            for y in Y:
                e=sign(11,x*y*(1+(j==2)))
                if e and e*x*y*(2-(j==2))%L in needed:
                    return True
    return False


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    for r,c in [(3,4),(5,3),(7,2),(19,1)]:
        primes=[p for p in primes_upto(2*r**c+1) if p not in (2,11,r)]
        pairs=list(combinations(primes,2))
        print('r',r,'cap',r**c,'pairs',len(pairs))
        for n in (60,120):
            pairs=[(q,t) for q,t in pairs if possible(r,c,q,t,n)]
            print('period',n,'remaining',pairs)
        assert not pairs
