"""Compute the exact elementary thresholds in three-families.tex.
Only integer arithmetic is needed.  No external files or dependencies.
"""
from math import isqrt


def radius(h):
    a = isqrt(h)
    return a + (a * (a + 1) < h)


def threshold(s, g):
    """At most g distinct p-primary phases, other primes at least s."""
    H = g * (g - 1) // 2
    # On (a-1)a < h <= a(a+1), the counting bound increases with h.
    ans = (s * (2 * H + 1)) // (s - 1)
    for a in range(1, radius(H) + 1):
        h = min(H, a * (a + 1))
        assert radius(h) == a
        ans = max(ans, 3 + (2 * h * (h - 1)) // a)
    return ans


def beta(p, q, r):
    """q-exponent forced in a p-free proper degree, for support p,q,r."""
    if p < 5:
        return 1
    a = 1
    while p > threshold(min(q, r), q**a):
        a += 1
    # The exceptional two-letter argument of new:oddcompanion.
    if p == 5 and q == 2 and r > 5:
        a = max(a, 2)
    return a


def ell(p):
    f = (p - 1) // 2
    return next(k for k in range(2, f + 1) if f % k == 0)


def fifth_odd(p, q, r):
    assert min(p, q, r) >= 3 and r > max(p, q) and len({p,q,r}) == 3
    if p == 3:
        return True
    b = q**beta(p, q, r)
    return p*p < 2*ell(p)*b*b


if __name__ == '__main__':
    print('g B_2 B_3')
    for g in [2,3,4,5,7,8,9,11,13,16,25]:
        print(g,threshold(2,g),threshold(3,g))
    print('Illustrations for q = 3, arbitrary prime r > p')
    print('p ell(p) beta b 2*ell*b^2 fifth-excluded')
    for p in [5,7,11,13,17,19,23]:
        b=3**beta(p,3,29)
        print(p,ell(p),beta(p,3,29),b,2*ell(p)*b*b,fifth_odd(p,3,29))
    print('For q = 7, p = 23 the least prime factor suffices by itself.')
    assert 23**2 < 2*ell(23)*7**2 and 23**2 > 6*7**2
