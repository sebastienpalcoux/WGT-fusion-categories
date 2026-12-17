"""Supplement to prime216.py for f16:extra1120. Run together, Python >= 3.10."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import gcd, isqrt
from prime216 import prime, options, compression, witnesses, possible, outside

if not __debug__:
    raise RuntimeError("Enable assertions")


def low_ok(M, N, z):
    return N * max(0, 2*M-z*z)**2 <= z*z*M


def lists(C, z, e, room, budget, M=1, N=1, H=1, start=0):
    for j in range(start, len(C)):
        u = C[j]
        r = room-u.m*u.k*u.k
        b = budget-(u.n if u.h == 1 and u.w % 3 else 0)
        m = M+(u.m if u.h == 1 else 0)
        n = N+(u.m if u.h == u.w == 1 else 0)
        h = max(H, u.h)
        if r < 0 or b < 0 or m*h*h > 3**e or not low_ok(m,n,z):
            continue
        yield (u,)
        for rest in lists(C,z,e,r,b,m,n,h,j):
            yield (u, *rest)


def search(e,z,c):
    C = Counter()
    result = defaultdict(list)
    for p in range(1121, 1602):
        if not prime(p):
            continue
        C['primes'] += 1
        J = sorted(options(p,e,z), key=lambda u: -u.m*u.k*u.k)
        C['orbit types'] += len(J)
        for L in lists(J,z,e,z*z-2,(z*z-1+z)//2):
            C['lists'] += 1
            for R in compression(p,L,z,c):
                C['two columns'] += 1
                A,q,g,S,J0,K,D,v,T,exact = R
                W = list(witnesses(p,*((A,L)+R[1:])))
                if not W:
                    continue
                C['witness'] += 1
                if not possible(p,L,z,c,*R):
                    continue
                C['internal rows'] += 1
                if not outside(L,z,W,*R):
                    continue
                C['external row'] += 1

                # Two distinct neutral witnesses, both low in these cases.
                assert e == 6 and all(u.h == 1 for u in L)
                assert any(u.k % 2 for u in L)
                M = 1+sum(u.m for u in L)
                N = 1+sum(u.m for u in L if u.w == 1)
                # h=3 would require M<=81.
                W = [w for w in W if M <= 81 or w[1] == 1]
                assert W and all(h == 1 for k,h,y,r in W)
                pairs = [(k,r,l,s) for (k,h,y,r),(l,H,b,s)
                         in combinations_with_replacement(W,2)
                         if r*k*k+s*l*l <= K and r*y*y+s*b*b <= D
                         and low_ok(M+r+s,N,z)]
                if not pairs:
                    continue
                C['two witnesses'] += 1
                assert M+min(r+s for k,r,l,s in pairs) > 81
                assert all(u.w == 1 for u in L)

                # Short vector x = t e0 + q, and its compression on {0} union I.
                t = (pow(g,-1,p)+p//2)%p-p//2
                lam = (A+g*sum(u.m*u.k*x for u,x in zip(L,q))+p//2)%p-p//2
                assert exact
                assert (A-lam)*t + sum(u.m*u.k*x for u,x in zip(L,q)) == 0
                assert all(y+t*u.k == (lam-c)*x for u,y,x in zip(L,v,q))
                assert z*z*(S+t*t) < p*p

                # At endpoints the short vector is an exact eigenvector.
                if lam in (-9,27) and (t+g*S) % abs(lam):
                    continue
                C['degree pairing'] += 1
                at_least = (p-1+63)//64
                counts = [k for k in range(11) if any(
                    low_ok(M+r+s+k*at_least,N,z) and
                    K-r*f*f-s*j*j >= k*at_least
                    for f,r,j,s in pairs)]
                if lam not in (-9,27) and max(counts) == 0:
                    assert lam != 0 or t+g*S != 0
                    continue
                C['remaining'] += 1
                assert len(L) == 1 and L[0].k == 1 and g == 400
                assert (p,L[0].m,t) in [(1601,100,-4),(1201,75,-3)]
                result[(p,L[0].m,t)].append((A,lam,q[0]))
    print("valuation",e,dict(C))
    for key, value in sorted(result.items()):
        print("  (p,m,t)",key,"(A,lambda,q)",sorted(value))
    return {k: sorted(v) for k,v in result.items()}


def active1601():
    # One primitive phase. A row of orbit size m has
    # coefficient k=1, contact y!=0 and cost m*y*y.
    types = []
    H = 324*116
    for m in range(25,100):
        if 1600 % m:
            continue
        b = isqrt(H//m)
        for y in range(-b,b+1):
            if y and y % 3 == 0 and m*(y+4) % 100 == 0:
                types.append((m,y))
    candidates = [L for n in (1,2,3) for L in combinations_with_replacement(types,n)
                  if sum(m for m,y in L) <= 99 and sum(m*y*y for m,y in L) == H]
    print("1601 active types",types,"norm solutions",candidates)
    assert not candidates


def row(m,n,k,h,A):
    """Relaxed size-m row sums against a different size-n orbit."""
    b = isqrt((324-m*k*k)*n//m)
    for y in range(-b,b+1):
        if m*y % n == 0 and (y-A*k*h*n) % 3 == 0 and (m*y//n-A*k*h*m) % 3 == 0:
            yield y


def inner1201():
    counts = Counter()
    for m,n in combinations_with_replacement((20,24,25),2):
        if m+n > 49:
            continue
        for k,h in product((1,2), repeat=2):
            for A,q in ((19,1),(-1,-1),(22,1),(-4,-1)):
                if m*k*k+n*h*h > 324-(A-9)**2-75-50:
                    continue
                counts['pairs'] += 1
                for a,b in product(row(m,75,k,1,A),row(n,75,h,1,A)):
                    c,d = q*a-3*k,q*b-3*h
                    if c*d == 0:
                        continue
                    lam = A-25*q
                    if m*c*c+n*d*d > (324-(lam-9)**2)*84:
                        continue
                    counts['I sums'] += 1
                    for r,s in product(row(25,m,1,k,A),row(25,n,1,h,A)):
                        assert r*c+s*d != 0
    print("1201 two extra orbits",dict(counts),"none pass")


def neutral1201():
    # p-inertia size 75 and 5 outside the principal intersection.
    for q in (1,-1):
        candidates = []
        for y in range(-4,5):
            B = [[7,75,75,25],[1,-15,3,1],[1,3,-10-5*y,y],
                 [5,15,15*y,-10-3*y]]
            # Reversing q switches all signs except across the vacuum.
            L = [[b if (i==0) != (j==0) else q*b
                  for j,b in enumerate(r)] for i,r in enumerate(B)]
            if all(sum(L[i][k]*L[k][j] for k in range(4)) == 324*(i==j)
                   for i,j in product(range(4), repeat=2)):
                candidates.append(L[2][3])
        print("1201 large outside orbit",q,candidates)
        assert candidates == [q]

    # Minimum squared length of a circulant row on I.
    for E,q in product((-18,-9,18),(1,-1)):
        vals = []
        for d in range(-18,19):
            if (d-q) % 3:
                continue
            t = (-15*q-E)//3-d
            if (t-24*q) % 3:
                continue
            a,b = divmod((t-24*q)//3,24)
            fee = (24-b)*(q+3*a)**2+b*(q+3*a+3)**2
            vals.append(3*fee+2*d*d+(d+E)**2)
        print("1201 circulant",E,q,min(vals))
        assert min(vals) == (219 if E == -9 else 381)


if __name__ == '__main__':
    assert search(5,9,0) == {}
    assert search(6,18,9) == {
        (1201,75,-3):[(-4,21,-1),(-1,24,-1),(2,27,-1),
                      (16,-9,1),(19,-6,1),(22,-3,1)],
        (1601,100,-4):[(16,-9,1)]
    }
    active1601()
    inner1201()
    neutral1201()
