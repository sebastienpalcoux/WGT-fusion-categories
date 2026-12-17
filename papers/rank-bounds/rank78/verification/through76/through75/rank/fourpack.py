"""Four simultaneous complete packets in the six-prime case."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod

from more import legitimate, period
from pairs import centered, exponent_pairs, shift_candidates

PRIMES = (5, 7, 11, 13)
INDICES = (1, 1, 1, 1)
C = prod(PRIMES)
L = period(60)
assert L % (16*27*C) == 0
DIVISORS = (1,)
for prime in PRIMES:
    DIVISORS += tuple(prime*x for x in DIVISORS)


def k(x, p):
    return centered(-x, p)


def meet(x, y, ordinary=False):
    g = gcd(x, y, 16*27*C)
    if ordinary and g == 1:
        return False
    return all(x % p == 0 or y % p == 0 or 2*g > p for p in PRIMES)


def exact_triples():
    odd = set()
    b = 0
    while 3**b <= (1+C)**2:
        for c in DIVISORS:
            if legitimate(0, b, c, PRIMES, INDICES):
                d = 3**b*c
                odd.update((d, -d))
        b += 1
    triples = []
    for a, b in combinations_with_replacement(sorted(odd), 2):
        c = -1-a-b
        if c < b or c not in odd:
            continue
        T = (a,b,c)
        if any(not meet(x,y,True) for x,y in combinations(T,2)):
            continue
        if any(sum(k(x,p)**2 for x in T) > p-1 for p in PRIMES):
            continue
        triples.append(T)
    assert triples == [(-1365, -715, 2079)]


def extensions(base, p, count):
    # Complete H_p by even degrees, all earlier packets already
    # complete. An even degree of valuation one must occur.
    target = (1-sum(k(x,p)*x for x in base)) % L
    cap = {q:q-1-sum(k(x,q)**2 for x in base) for q in PRIMES}
    need = {q:-1-sum(k(x,p)*k(x,q) for x in base) for q in PRIMES if q > p}
    assert target % 4 == 2 and cap[p] == count and count in (2,3)
    choices = defaultdict(list)
    for (a,b),c in product(exponent_pairs(60,1), DIVISORS):
        if c % p == 0 or any(c % t for t in PRIMES if t < p):
            continue
        if not legitimate(a,b,c,PRIMES,INDICES):
            continue
        d = (2**a*3**b*c) % L
        if abs(k(d,p)) != 1 or any(k(d,q)**2 > cap[q] for q in PRIMES):
            continue
        if any(not meet(d,x) for x in base):
            continue
        choices[k(d,p)*d % L].append(d)

    out = set()
    for x in choices:
        if x % 4 != 2:
            continue
        for y in (choices if count == 3 else [0]):
            z = (target-x-y) % L
            if z < y or z not in choices:
                continue
            terms = [x,y,z] if count == 3 else [x,z]
            for R in product(*(choices[t] for t in terms)):
                if any(sum(k(u,p)*k(u,q) for u in R) != n for q,n in need.items()):
                    continue
                if any(sum(k(u,q)**2 for u in R) > cap[q] for q in PRIMES):
                    continue
                if gcd(*(u for u in base+R if u % p), 6*C) != 1:
                    continue
                if any(not meet(r,s) for r,s in combinations(R,2)):
                    continue
                out.add(tuple(sorted(R)))
    return sorted(out)


def eight_odd():
    exact_triples()
    odd = (2079, 1365, 715, 1365, 715, 1365, 715)
    five = extensions(odd,5,3)
    assert five == [(364,3564,6006), (364,109824,112266)]
    for triple in five:
        assert not extensions(odd+triple,7,2)
    print("Four packets, t=8   odd triples 1   five-extensions 2   survivors 0")


def four_odd():
    odd, even = set(), set()
    for (a,b),c in product(exponent_pairs(60), DIVISORS):
        if a and b and c == C:
            continue
        if not legitimate(a,b,c,PRIMES,INDICES):
            continue
        d = 2**a*3**b*c
        for x in (d,-d):
            if a:
                even.add(x % L)
            elif k(x,5) >= 0:
                odd.add(x % L)

    # The parity vector of the three odd contributions must be all ones.
    parity = {d: sum((k(d,p) % 2) << i for i,p in enumerate(PRIMES)) for d in odd}
    possible = shift_candidates(odd, even, L)
    tests = 0
    for a in sorted(x for x in odd if x % 5):
        for b in sorted(odd):
            if b % 5 and b < a:
                continue
            if not meet(a,b,True):
                continue
            for c in possible(a,b):
                if c < b or parity[c] != 15 ^ parity[a] ^ parity[b]:
                    continue
                h = -(1+a+b+c)//2
                for t in (h,h+L//2):
                    e = (a+t) % L
                    if e not in even:
                        continue
                    f = (b+t) % L
                    if f not in even:
                        continue
                    g = (c+t) % L
                    if g not in even:
                        continue
                    tests += 1
                    Z = (a,b,c,e,f,g)
                    if any(not meet(x,y,True) for x,y in combinations(Z,2)):
                        continue
                    if any(sum(k(x,p)**2 for x in Z) > p-1 for p in PRIMES):
                        continue
                    if any(all(x % p == 0 for x in Z) for p in (3,*PRIMES)):
                        continue
                    if b % 5:
                        # Then c also omits five. The fourth proper five-degree
                        # is determined up to sign and gives no new odd member.
                        A = (a,b,c)
                        y = (1-sum(A)) % L
                        if any(gcd(x,y,3*C) < 3 for x in A) or gcd(y,*A,3*C) != 1:
                            continue
                        if any(sum(k(x,p)**2 for x in Z+(y,)) > p-1 for p in PRIMES):
                            continue
                        if any(sum(k(x,p)*k(x,5) for x in A+(y,)) != -1
                               for p in PRIMES[1:]):
                            continue
                    raise AssertionError(Z)
    assert tests == 5
    print("Four packets, t=4   short list", tests, "  survivors 0")


def verify():
    four_odd()
    eight_odd()


if __name__ == '__main__':
    verify()

