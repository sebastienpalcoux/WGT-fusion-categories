"""Six fours, sparse five, doubled seven and a packet at seventeen."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt


def center(x, p):
    return (x + p//2) % p - p//2


def test(a):
    P = 5**(2*a-1)
    n = 144
    L = 16*81*gcd(2**n-1, 3**n-1)
    assert L % (16*81*5*7*17) == 0
    assert 16*3*(2**n-1) % L == 16*(2**(3*n)-1) % L == 0
    assert 81*(3**n-1) % L == 0
    X, Y, Z = set(), set(), set()
    for s in range(4+n):
        for r, u, v in product(range(4+(n if s else 3*n)),
                               [5**h for h in range(a)]+[P], (1, 17)):
            d = 2**r * 3**s * u * v
            parts = [w for w in (2**r, 3**s, u, v) if w > 1]
            if len(parts) not in (2, 3) or 2*d <= 7*max(parts):
                continue
            if v == 1 and (2*d <= 17*max(parts) or abs(center(-d,17)) > 3):
                continue
            k = center(-2*d,7)
            if abs(k) > 2 or (r == 0 and abs(k) == 1):
                continue
            if (r == 0 or s == 0) and u < P and 2*u*v <= 5**a:
                continue
            if r < 4 and s < 3:
                if d < P-isqrt(P+P//5-1) or center(d,P)**2 > P+P//5-1:
                    continue
            A = X if not r else Y if abs(k) == 2 else Z
            A.add((d if k > 0 else -d) % L)
    count = 0
    for x, y in product(X,Y):
        z = (1-x-y) % L
        if z not in Z:
            continue
        if any(gcd(i,j,L) <= 3 for i,j in combinations((x,y,z),2)):
            continue
        if sum(center(-i,17) for i in (x,y,z)) != -1:
            continue
        count += 1
    return len(X), len(Y), len(Z), count


def verify():
    def c(b):
        return F(1,64) - F(1,b*b)
    R = F(1,10**8) + F(6,16) + F(2,7) + F(1,17) + F(36,64) - 1
    assert R - 2*c(42) - F(8999,100000) - F(2256,100000) < F(13938,100000) < 10*c(25)
    rows = [test(a) for a in (2,3)]
    assert rows == [(164,12255,12257,0), (164,14949,14950,0)]
    print("Sparse five, doubled seven and seventeen", rows)


if __name__ == "__main__":
    verify()
