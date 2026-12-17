"""One pair of fours with complete packets at 5, 7 and doubled 11."""
from collections import defaultdict
from itertools import product, combinations_with_replacement
from math import gcd
from eleven import L, minima, meet, weights
from pairs import centered, exponent_pairs
from more import legitimate

P = ((5,1), (7,1), (11,2))


def degree(x):
    a, b, c, s = x
    return 2**a * 3**b * c * s % L


def coeff(x):
    return tuple(centered(-j*degree(x), p) for p, j in P)


def lists():
    odd, even, moving = [], [], []
    for (a, b), c in product(exponent_pairs(60), (5,35,55,385)):
        if a == b == 0 and c == 5:
            continue
        d = 2**a * 3**b * c
        if abs(centered(-d, 7)) > 1:
            continue
        x = abs(centered(-2*d, 11))
        if x == 1 and not a:
            group = moving
        elif x in (0,2) and legitimate(a,b,c,(5,7,11),(1,1,2)):
            group = even if a else odd
        else:
            continue
        group.extend((a, b, c, s) for s in (-1,1))
    assert (len(odd), len(even), len(moving)) == (192, 13062, 34)
    return odd, even, moving


def patterns(Q, K, entries):
    allowed = [(*d,s) for i,d in enumerate(Q) if K >> i & 1 for s in (-1,1)]
    W = [degree(x) for x in allowed[::2]]
    odd, even, moving = [[d for d in pool if all(meet(degree(d), x) for x in W)]
                         for pool in entries]
    by = defaultdict(list)
    for e in even + allowed[2:]:
        by[2*degree(e) % L].append(e)
    for a in allowed[:2]:
        for b, c in combinations_with_replacement(odd+moving, 2):
            if (b in moving or c in moving) and b != c:
                continue
            if not meet(degree(b), degree(c)):
                continue
            if b != c and abs(1+a[3]+b[3]+c[3]) != 2:
                continue
            for e in by.get((-1-degree(a)-degree(b)-degree(c)) % L, ()):
                if not all(meet(degree(e), degree(v)) for v in (a,b,c)):
                    continue
                if not all(sum(v) == j for v, (_,j) in
                           zip(zip(*map(coeff, (a,b,c,e,e))), P)):
                    continue
                U = [(*x,1) for x in Q] + [b,c] + ([e] if e[2] % 5 == 0 else [])
                if any(sum(x*x for x in v) > j*(p-j)
                       for v, (p,j) in zip(zip(*map(coeff, U)), P)):
                    continue
                yield a,b,c,e


def triples(maxb):
    fixed, moving = [], []
    for (a,b), c in product(exponent_pairs(60,1,maxb), (5,35)):
        d = 2**a * 3**b * c
        x, y = centered(-d,7), centered(-2*d,11)
        if abs(x) > 1 or abs(y) > 2:
            continue
        if gcd(d,945) < 6 or gcd(d,1134) < 6:
            continue
        if x and gcd(d,99 if maxb else 1056) < 4:
            continue
        (fixed if abs(y)==2 else moving).append((d % L, a,b,c,x,y))
    assert (len(fixed),len(moving)) == ((100,100) if maxb else (1079,1078))
    by = defaultdict(list)
    for h in moving:
        by[h[0]*h[5] % L].append(h)
    for f,g in combinations_with_replacement(fixed,2):
        if gcd(f[0],g[0],L) < 6:
            continue
        for h in by.get((190-f[0]*(f[5]//2)-g[0]*(g[5]//2)) % L,()):
            if gcd(h[0],f[0],L) < 6 or gcd(h[0],g[0],L) < 6:
                continue
            if sum(x[4]*x[5] for x in (f,g,h,h)) != -2:
                continue
            if gcd(f[0],g[0],h[0],1134,945) != 1:
                continue
            yield f,g,h


def verify():
    entries = lists()
    Q1 = ((0,2,11),(1,4,7),(3,0,77),(3,0,77))
    Q2 = ((0,1,77),(1,0,77),(1,4,7),(5,1,11))
    found = set()
    for Q in weights():
        for K in sorted({K for A,B,K,H in minima(Q) if (A,B)!=(8,5)}):
            for a,b,c,e in patterns(Q,K,entries):
                x, y, z, t = (centered(degree(u),L) for u in (a,b,c,e))
                if y < 0:
                    y,z = z,y
                assert (y,z) in ((945,-385),(385,945),(945,-1485))
                assert all(abs(u) == 2**d[0]*3**d[1]*d[2]
                           for u,d in ((x,a),(t,e)))
                assert sorted(2**d[0]*3**d[1]*d[2]*d[3] for d in (b,c)) == sorted((y,z))
                found.add((Q,x,y,z,t))
    assert found == {(Q1,99,945,-385,-330), (Q1,-99,385,945,-616),
                     (Q2,231,945,-1485,154)}
    assert not list(triples(4))
    cases = []
    for f,g,h in triples(None):
        if f[4]:
            f,g = g,f
        assert (f[4],g[4],h[4]) == (0,-1,0) and g[5]==2
        if g[2] == 1:
            assert f[1] == 1 and g[1]%60 == h[1]%60 == 3
            assert h[2]==0 and h[3]==35 and h[5]==1 and g[3]==5
            cases.append(1)
        elif g[1] == 1:
            assert f[1]%60 not in (0,1) and h[1]%60 not in (0,1)
            cases.append(2)
        else:
            assert f[2] >= 4 and g[2] >= 4 and h[2] == 0
            cases.append(3)
    assert sorted(cases) == [1,1,2,2,2,2,3]
    print("One pair with doubled eleven   patterns", len(found),
          "   residual cases", sorted(cases), "   extensions 0")


if __name__ == "__main__":
    verify()
