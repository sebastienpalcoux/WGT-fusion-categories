"""Reduction for 960 < p <= 1009. Requires lower216.py, reduce216.py, prime216.py."""
from lower216 import (after_one, combinations_with_replacement, Counter, low_ok)
from math import gcd

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(e,z,c):
    C, residual = Counter(), Counter()
    for p,L,R,W in after_one(960,1009,e,z,c,C):
        A,q,g,S,J,K,D,v,T,exact = R
        assert p == 1009 and e == 6
        assert any(u.k % 2 for u in L) and any(u.h == 1 for u in L)
        M = 1+sum(u.m for u in L if u.h == 1)
        N = 1+sum(u.m for u in L if u.h == u.w == 1)
        H = max(u.h for u in L)

        # Two witnesses with the determinant as well as the individual costs.
        for (k,h,b,r),(l,h2,B,s) in combinations_with_replacement(W,2):
            m = M+(r if h==1 else 0)+(s if h2==1 else 0)
            if not low_ok(m,N,z) or m*max(h,h2,H)**2 > 729:
                continue
            U = K-r*k*k-s*l*l
            V = D-r*b*b-s*B*B
            if min(U,V)<0 or (exact and U*V<(T+r*k*b+s*l*B)**2):
                continue
            break
        else:
            continue
        C['two witnesses'] += 1

        t = (pow(g,-1,p)+p//2)%p-p//2
        P = sum(u.m*u.k*b for u,b in zip(L,q))
        y0 = A*t+P
        lam = (A+g*P+p//2)%p-p//2
        eigen = (exact and y0==t*lam and
                 all(y+t*u.k==(lam-c)*b for u,y,b in zip(L,v,q)))
        if eigen and lam in (-9,27) and (t+g*S)%abs(lam):
            continue
        C['endpoint pairing'] += 1
        assert (t+g*S)%3 == 0
        if 729*(t*t+S) >= 9*p*p:
            assert J in (14,28) and t%J == 0 and gcd(J,3*p) == 1
            assert 729*(t*t+S) < 9*p*p*J
            C['large norm'] += 1

        if (y0*y0-729*t*t)%5:
            continue
        C['modulo 5'] += 1
        if A >= 0 and (y0*y0-729*t*t)%25:
            continue
        C['modulo 25'] += 1
        assert eigen and lam == 27
        assert all(u.d%125==0 for u in L)
        index = min(u.n*u.h for u in L)
        if index <= 40:
            C['force disjoint'] += 1
            continue
        if any(u.w==1 and u.h==3 for u in L):
            assert M > 36
            C['fixed high'] += 1
            continue
        assert A == 17 and all(u.k == u.h == 1 for u in L)
        assert t == 14 and S == 140 and all(x == 1 for x in q)
        stat = tuple(sorted((u.n,u.w) for u in L))
        residual[stat] += 1

    print("valuation",e,dict(C))
    for k,num in sorted(residual.items()):
        print("  (n,w) by orbit",k,"count",num)


if __name__ == '__main__':
    check(5,9,0)
    check(6,18,9)

