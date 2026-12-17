"""Fifth exponents without a cutoff, at dyadic and ternary valuations eight.
Run with Python 3, assertions enabled, no external packages.
"""
from collections import Counter
from functools import lru_cache
from itertools import product


def dot(a, b):
    assert len(a) == len(b)
    return sum(x*y for x, y in zip(a, b))


def power5(x):
    assert x
    p = 1
    while x % (5*p) == 0:
        p *= 5
    return p


def one_odd():
    # The case of a single proper odd label and a row of degree 108.
    assert all((215 + s*5*3**i) % 125
               for s, i in product((-1, 1), (2, 3, 4)))
    assert all((v + s) % 27 for v, s in product((40, 200), (-1, 1)))
    assert all((s + 40) % 9 for s in (-1, 1))
    assert all((s + 40 + t*3*5**k) % 27
               for s, t, k in product((-1, 1), (-1, 1), (2, 3)))
    for f, g, h in product(range(-3, 4), repeat=3):
        if (f+h) % 2 and abs(f)+abs(g)+abs(h) <= 4:
            assert (145*f+430*g+1295*h) % 625
    print("Single odd label with a 108 ruled out.")


def make_options():
    # Table of r with 8|X| dividing l+2r.
    result = {}
    for x in (36, -324, 108):
        c = 4 if x == 108 else 2
        for u, sign in product(range(1, 15), (-1, 1)):
            r = c*sign*5**u
            result.setdefault((x, (-2*r) % (8*abs(x))), []).append(r)
    return result


OPTIONS = make_options()


def row_options(x, l):
    return OPTIONS.get((x, l % (8*abs(x))), ())


def at_g(r, J):
    return any((215+2*(e-1)*r+dot(t, J)) % (8*r) == 0
               for t in product((-1, 1), repeat=3) for e in (0, 1))


def odd5(B, J):
    # Transport to each odd position. Zero also allows a label outside U.
    for i, y in enumerate(J):
        p = power5(y)
        other = [v for v in J if v % 9 == 0 and v % p]
        if not any((B[i] + dot(z, other)) % p == 0
                   for z in product(range(-12, 13), repeat=len(other))):
            return False
    return True


@lru_cache(maxsize=10000)
def partner5(x, r, singleton, odd):
    # Divide by the dyadic part of the signed partner degree r.
    v = power5(r)
    b = 215 if x == 108 else 1+4*x
    a = 4 if x == 108 else 2
    cs = range(-12//a, 12//a+1)
    if singleton:
        cs = [k for k in cs if not k or k % 2]
    other = [w for w in odd if w % v]
    return any((b + dot(t, other)) % v == 0
               for t in product(cs, repeat=len(other)))


def checks(X, n):
    m = len(X)
    F = ((1, 1, 1), (-1, 1, -1), (-1, -1, 1))[:m]
    G = ((-1, 1, 1), (1, -1, 1), (1, 1, -1))[:n]
    B = [sum((1+4*x)*r[i] for x, r in zip(X, F))+430*sum(g[i] for g in G)
         for i in range(3)]
    bound = min(power5(v) for v in B)
    assert bound <= 25
    kw = [sum(f[i] for f in F)-2*sum(g[i] for g in G) for i in range(3)]
    c = -16+m+2*n+4*sum(X)-432*n
    assert (m+2*n-12)**2+20*m+32*n+dot(kw, kw) == 144
    u2, u3 = (6, 10) if bound == 25 else (5, 9)
    assert 5180+972*bound < 5**(u2+1)
    assert 5180+972*(bound+5**u2) < 5**(u3+1)
    assert 5180+972*(bound+5**u2+5**u3) < 5**15
    odds = [(s*5**j*3**i, 5**j) for j in range(1, u3+1)
            for i in range(1, 5) for s in (-1, 1)]
    stats = Counter()
    for ((A, a), (D, d), (L, l)) in product(odds, repeat=3):
        if min(a, d, l) > bound or (a > 5**u2)+(d > 5**u2)+(l > 5**u2) > 1:
            continue
        J = (A, D, L)
        FR = [row_options(X[0], 1+A+D+L)]
        if not FR[0]:
            continue
        if m > 1:
            FR.extend([row_options(X[1], 1-A+D-L), row_options(X[2], 1-A-D+L)])
            if not all(FR):
                continue
        stats['F'] += 1
        GR = []
        for g in G:
            opts = [r for r in row_options(108, dot(g, J)-217) if at_g(r, J)]
            if not opts:
                break
            GR.append(opts)
        if len(GR) != n:
            continue
        stats['G'] += 1
        if not odd5(B, J):
            continue
        stats['odd'] += 1
        vm = c+dot(kw, J)
        odd = tuple(y for y in J if not y % 9)
        for R in product(*FR, *GR):
            if (vm+2*sum(R[:m])-4*sum(R[m:])) % 128:
                continue
            stats['vac'] += 1
            if not all(partner5(x, r, R.count(r) == 1, odd)
                       for x, r in zip(X+(108,)*n, R)):
                continue
            stats['partner'] += 1
            yield R, J
    print(X, n, *(stats[k] for k in ('F', 'G', 'odd', 'vac', 'partner')))


def last_row(X, r, J):
    # One position in F, none in G. Test its partner and largest odd degree.
    for C in product((-3, -1, 1, 3), repeat=3):
        b = -1-sum(C)
        if b % 4 or (b-4)**2 + 4*dot(C, C) != 76:
            continue
        if (2+8*X+2*dot(C, J)+(b-8)*r) % (64*r):
            continue
        i = max(range(3), key=lambda k: abs(J[k]))
        for a, h in product(range(-12, 17), repeat=2):
            D = (a, h, -1-4*C[i]-a-h)
            u = 128+8*D[i]-17-4*C[i]**2-dot(D, D)
            if u < 0 or (J.count(J[i]) == 1 and u):
                continue
            if (1+4*X+2*r*C[i]+dot(D, J)-8*J[i]) % (128*J[i]) == 0:
                return True
    return False


def run():
    assert __debug__
    one_odd()
    print("Signed X, n, triples at F, G, odd transport, tuples at vacuum, partner transport")
    result = []
    for m, n in ((1, 1), (1, 2), (1, 3), (3, 1), (3, 0), (1, 0)):
        for X in product((36, -324), repeat=m):
            for R, J in checks(X, n):
                if m+n == 1 and not last_row(X[0], R[0], J):
                    continue
                result.append((X, n, R, J))
    print("Before ternary transport", result)
    assert set(result) == {((36,), 1, (10, 20), (45, -75, 2025)),
                           ((36,), 1, (10, 20), (45, 2025, -75))}
    for _, _, (_, r), J in result:
        # The only term eligible in Q is -75, with sign + on the G row.
        assert all((-1+2*r+y) % 27 for y in (0, -75))
    print("No assignment passes.")


if __name__ == '__main__':
    run()
