"""Degree pairings for 1009 < p <= 1120. Requires reduce216.py, prime216.py."""
from reduce216 import (Counter, combinations_with_replacement, prime, options,
                       lists, compression, witnesses, possible, outside, low_ok)

if not __debug__:
    raise RuntimeError("Enable assertions")


def after_one(lo, hi, e, z, c, C):
    for p in range(lo + 1, hi + 1):
        if not prime(p):
            continue
        C['primes'] += 1
        J = sorted(options(p, e, z), key=lambda u: -u.m*u.k*u.k)
        C['orbit types'] += len(J)
        for L in lists(J, z, e, z*z-2, (z*z-1+z)//2):
            C['lists'] += 1
            for R in compression(p, L, z, c):
                C['two columns'] += 1
                A, *rest = R
                W = list(witnesses(p, A, L, *rest))
                if not W:
                    continue
                C['witness'] += 1
                if not possible(p, L, z, c, *R):
                    continue
                C['internal rows'] += 1
                if not outside(L, z, W, *R):
                    continue
                C['external row'] += 1
                yield p, L, R, W


def check(e, z, c):
    C, cases = Counter(), Counter()
    for p, L, R, W in after_one(1009, 1120, e, z, c, C):
        A, q, g, S, J, K, D, v, T, exact = R
        assert p == 1051 and e == 6 and all(u.h == 1 for u in L)
        assert any(u.k % 2 for u in L)
        M = 1+sum(u.m for u in L)
        N = 1+sum(u.m for u in L if u.w == 1)
        assert M > 81
        W = [w for w in W if w[1] == 1]
        if not any(r*k*k+s*l*l <= K and r*y*y+s*b*b <= D and low_ok(M+r+s,N,z)
                   for (k,h,y,r),(l,H,b,s) in combinations_with_replacement(W,2)):
            continue
        C['two witnesses'] += 1
        t = (pow(g,-1,p)+p//2)%p-p//2
        lam = (A+g*sum(u.m*u.k*x for u,x in zip(L,q))+p//2)%p-p//2
        assert (g,t) == (800,-67) and exact
        assert (A-lam)*t + sum(u.m*u.k*x for u,x in zip(L,q)) == 0
        assert all(y+t*u.k == (lam-c)*x for u,y,x in zip(L,v,q))
        if lam in (-9,27) and (t+g*S) % abs(lam):
            continue
        C['endpoint pairing'] += 1
        assert M == N == 120 and S in (2093,5243)
        assert (t+g*S) % 3 == 0 and 729*(t*t+S) < 9*p*p
        cases[A,lam] += 1
        if t*(lam**2-729) % 5:
            continue
        C['modulo 5'] += 1
        assert 243-9*A < 210
        assert t*(lam**2-729) % 25
    C['modulo 25'] = 0
    print("valuation",e,dict(C))
    if cases:
        print("interior (A,lambda): count",dict(sorted(cases.items())))


if __name__ == '__main__':
    check(5,9,0)
    check(6,18,9)

