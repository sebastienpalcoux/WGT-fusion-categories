"""Two large exponents forced by a single sparse prime at rank <= 77."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
from math import gcd, prod


# Sparse prime, product of packet primes, exponent threshold.
cases = (
    (5, 7, 9), (5, 77, 9), (5, 91, 9), (7, 65, 9), (7, 85, 9), (7, 715, 9),
    (11, 35, 7), (11, 595, 7), (13, 35, 7), (13, 77, 7), (13, 385, 7),
    (17, 55, 5), (17, 385, 5),
)
height = 50
limit = 120
bound = 2500


@lru_cache(None)
def coefficients(p, m):
    # C=1 plus at most three p-powers of even exponent.
    terms = [0] + [p**i for i in range(0, m, 2)]
    return tuple(1+sum(row) for row in combinations_with_replacement(terms, 3))


@lru_cache(None)
def powers(y, modulus):
    out = defaultdict(list)
    r = y
    for e in range(2, bound + 1):
        r = (r*y) % modulus
        out[r].append(e)
    return out


def small(p, K, n):
    """Enumerate gamma < 50 by a residue table at p^n."""
    Q = tuple(q for q in (5, 7, 11, 13, 17) if K % q == 0)
    assert prod(Q) == K and min(Q) <= 7
    assert (3**(limit-1) * p**(height-1) * K)**5 < 2**bound
    P = p**n
    out = set()
    for x, y in ((2, 3), (3, 2)):
        table = powers(y, P)
        for f in range(2, limit):
            z = x**f * K
            for c in coefficients(p, n):
                t = pow(c*z, -1, P)
                for s in (1, -1):
                    for e in table.get((s*t) % P, ()):
                        r = y**e*z*s
                        for g in range(n, height, 2):
                            u = p**g
                            if (x**f*u*K)**(min(Q)-2) <= y**e:
                                continue
                            if any(all((j*r*u//q-1) % q for j in (1, 2))
                                   for q in Q):
                                continue
                            C = pow(r, -1, u)
                            if C not in coefficients(p, g-2):
                                continue
                            a, b = (f, e) if x == 2 else (e, f)
                            out.add((a, b, g, C))
    return sorted(out)


@lru_cache(None)
def exponents(p):
    """Index the unit residues modulo p^50 by successive power lifting."""
    g = next(i for i in range(2, p)
             if pow(i, p-1, p*p) != 1
             and len({pow(i, e, p) for e in range(p-1)}) == p-1)
    P = p**height
    order = p-1
    base = {pow(g, i, p): i for i in range(order)}
    correction = {i: pow(g, -i, P) for i in range(order)}
    steps = []
    for j in range(1, height):
        T = p**(j+1)
        digits = {pow(g, order*k, T): (order*k, pow(g, -order*k, P))
                  for k in range(p)}
        assert len(digits) == p
        steps.append((T, digits))
        order *= p
    assert order == P//p * (p-1) and pow(g, order, P) == 1

    @lru_cache(None)
    def index(c):
        a = base[c % p]
        r = c * correction[a] % P
        for T, digits in steps:
            h, w = digits[r % T]
            a += h
            r = r*w % P
        assert 0 <= a < order and pow(g, a, P) == c % P
        return a

    return index, order


def large(p, K):
    """Bound y-exponent from below whenever the x-exponent is small."""
    index, order = exponents(p)
    least = order
    for x, y in ((2, 3), (3, 2)):
        u = index(y)
        h = gcd(u, order)
        T = order//h
        inv = -pow(u//h, -1, T)
        offsets = [index(K*s) + f*index(x)
                   for s in (1, -1) for f in range(2, limit)]
        for c in coefficients(p, height):
            a = index(c)
            for k in offsets:
                if (a+k) % h == 0:
                    least = min(least, ((a+k)//h*inv) % T)
        assert T > 2**79
    return least


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for p, K, n in cases:
        left = small(p, K, n)
        least = large(p, K)
        print(p, K, n, left, least, flush=True)
        assert least > 2**79
        assert left == ([(116, 140, 9, 15676)] if (p, K) == (5, 91) else [])


if __name__ == "__main__":
    verify()
