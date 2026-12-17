"""A moving pair in the seven-packet, together with packets at five and q."""
from collections import defaultdict
from itertools import combinations, product
from math import gcd

from more import period
from pairs import centered, exponent_pairs


def rows(q, j, P):
    L = period(P)
    assert L % (16*27*5*7*q) == 0 and q < 32

    def packet7(t):
        for (a,b),c in product(exponent_pairs(P), (1,5,q,5*q)):
            d = 2**a*3**b*c
            f = max(2**a,3**b, q if c % q == 0 else 1, 5 if c % 5 == 0 else 1)
            if 2*d <= 7*f or (c % q and 2*d <= q*f):
                continue
            u,v,w = centered(-t*d,7), centered(-d,5), centered(-j*d,q)
            if abs(u) != 1 or abs(v) > 1 or t*w*w > j*(q-j):
                continue
            if j == 2 and (abs(w) > 2 or (t == 1 and abs(w) == 1)):
                continue
            yield (d % L, u, v, w)

    fixed = list(packet7(1))
    index = defaultdict(list)
    for f in fixed:
        index[f[0]*f[1] % L].append(f)
    out = set()
    odd = [y for y in fixed if y[0]%2]
    for x in packet7(2):
        # If the moving degree is even, one fixed degree is odd.
        for y in (fixed if x[0]%2 else odd):
            for z in index.get((1-x[0]*x[1]-y[0]*y[1]) % L, ()):
                A = (x, min(y,z), max(y,z))
                if gcd(*(u[0] for u in A),L) != 1:
                    continue
                if min(gcd(u[0],v[0],L) for u,v in combinations(A,2)) < 4:
                    continue
                if sum(u[2] != 0 for u in A) != 1:
                    continue
                if sum(u[1]*u[2] for u in A) != -1:
                    continue
                if sum(u[1]*u[3] for u in A) != -j:
                    continue
                if sum(u[3]**2 for u in A)+x[3]**2 > j*(q-j):
                    continue
                out.add(A)
    return sorted(out)


def five_extensions(A, q, j, P):
    L = period(P)
    x,y,z = A
    base = [r for r in (x,x,y,z) if r[2]]
    target = 1-sum(d*v for d,u,v,w in base)
    goal = -j-sum(v*w for d,u,v,w in base)
    cap = j*(q-j)-sum(w*w for d,u,v,w in (x,x,y,z))
    choices = defaultdict(list)
    for (a,b),c in product(exponent_pairs(P),(7,7*q)):
        d = 2**a*3**b*c % L
        k,h = centered(-d,5), centered(-j*d,q)
        if abs(k) != 1 or h*h > cap or (j == 2 and abs(h) > 2):
            continue
        if any(gcd(d,u[0],L) < 3 for u in base):
            continue
        if h and any(u[3] and 2*gcd(d,u[0],L) <= q for u in A):
            continue
        choices[k*d % L].append((d,k,h))
    answers = set()

    def pair(total):
        for key in choices:
            yield from product(choices[key], choices.get((total-key) % L, ()))

    assert len(base) == 2
    for D in pair(target):
        if sum(k*h for d,k,h in D) != goal or sum(h*h for d,k,h in D) > cap:
            continue
        if gcd(*(r[0] for r in base+list(D)),L) != 1:
            continue
        if j == 2:
            M = [d for d,k,h in D if abs(h) == 1]
            if len(M) not in (0,2) or len(set(M)) > 1:
                continue
        if any(gcd(x[0],y[0],L)<3 for x,y in combinations(D,2)):
            continue
        answers.add(tuple(sorted(D)))
    return sorted(answers)


def verify():
    for q,j,P in ((11,2,60),(11,1,60),(17,1,48),(19,1,36)):
        R = rows(q,j,P)
        if q == 11:
            assert R == [((d,1,-1,0), (55,1,0,0), (d+54,-1,0,j))
                         for d in (66,2376,9085876866)]
            for r in R:
                assert not five_extensions(r,q,j,P)
        else:
            assert not R
        print("Doubled seven, q =", q, "index", j, "  triples", len(R), "  survivors 0")


if __name__ == '__main__':
    verify()
