"""Finite congruences for exceptional denominator-four rows and H_5."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd

PERIOD = 36
MOD = 16 * 27 * gcd(2**PERIOD - 1, 3**PERIOD - 1)
TWO = range(1, 40)
THREE = range(1, 39)


def centered(x, p):
    return (x + p // 2) % p - p // 2


def signed5(d):
    k = centered(-d, 5)
    return k*d if abs(k) == 1 else 0


def extension_set(row, p):
    """Residues of the valuation of M above a distinguished summand."""
    v, u, r, s, w, t = row
    D = (7*2**v, 7*3**u, 2**r*3**s, 7*2**w*3**t)
    E = (v, 0, r, w) if p == 2 else (0, u, s, t)
    i = 0 if p == 2 else 1
    possible = {E[i] % PERIOD}
    ties = [(a, b) for a, b in combinations(range(4), 2)
            if (E[a] - E[b]) % PERIOD == 0]
    assert len(ties) <= 1
    for a, b in ties:
        if (E[a] != E[b] and min(E[a], E[b]) < (4 if p == 2 else 3)):
            continue   # one index is in the nonperiodic part
        unit_sum = sum(signed5(D[h]) // p**E[h] for h in (a, b))
        delta = 0
        while unit_sum % p == 0:
            unit_sum //= p
            delta += 1
            assert delta < (4 if p == 2 else 3)
        assert all((E[h] - E[a] - delta) % PERIOD
                   for h in range(4) if h not in (a, b))
        if i in (a, b):
            possible.update((E[i] + j) % PERIOD for j in range(delta+1))
    return possible


def packets57():
    def term(d):
        return signed5(d) % MOD
    xy = defaultdict(list)
    for v, u in product(TWO, THREE):
        x, y = term(7*2**v), term(7*3**u)
        if x and y:
            xy[(1-x-y) % MOD].append((v, u))
    ts = [(w, t, term(7*2**w*3**t)) for w, t in product(TWO, range(39))]
    rows, repeated = [], []
    for r, s in product(TWO, THREE):
        z = term(2**r*3**s)
        if not z:
            continue
        for v, u in xy.get((2*z) % MOD, ()):
            repeated.append((v, u, r, s))
        for w, t, x in ts:
            if x:
                for v, u in xy.get((z+x) % MOD, ()):
                    rows.append((v, u, r, s, w, t))
    assert (len(rows), len(repeated)) == (16, 1)
    assert all(min(v, r) == 1 for v, u, r, s in repeated)
    rows = [row for row in rows if min(row[0], row[2]) > 1]
    assert len(rows) == 9
    for row in rows:
        e2 = extension_set(row, 2)
        e3 = extension_set(row, 3)
        for a, b, j, sign in product(e2, e3, (1, 2), (-1, 1)):
            n = 2**a * 3**b
            assert (7*n+sign) % 5 or (5*j*n+sign) % 7
    print("Packets 5,7     ordinary 16   repeated 1   gcd 9   survivors 0")


def rare_four():
    m = 32 * 27 * 7 * gcd(2**72-1, 3**72-1, 7**72-1)
    X = [pow(2, a, m) for a in range(1, 77)]
    Y = [pow(3, a, m) for a in range(1, 75)]
    Z = [pow(7, a, m) for a in range(1, 73)]

    def pairs(p, powers):
        odds = {t*x % m for t, x in product((5, -5), powers)}
        evens = {a*x % m for a, x in product(odds, X)}
        return product((a for a in odds if (a+1) % p == 0),
                       (e for e in evens if (e+1) % p == 0))

    odds5 = {x*y*t % m for x, y, t in product(Y, Z, (1, -1))}
    evens5 = {a*x % m for a, x in product(odds5, X)}
    table = defaultdict(list)
    for b, f in pairs(7, Y):
        table[(f-b) % m].append((b, f))
    rows = set()
    for a, e in pairs(3, Z):
        for b, f in table.get((e-a) % m, ()):
            c, g = (-1-e-f) % m, (-1-e-b) % m
            if c in odds5 and g in evens5:
                rows.add((a, e, b, f, c, g))
    assert len(rows) == 5
    for a, e, b, f, c, g in rows:
        div = min(32, 4*max(value & -value for value in (e, f, g)))
        assert (1-c-g) % div
    print("Four primes     residues 5    trace survivors 0")


def rare_five():
    odd, even = set(), set()
    P = (5, 7, 13)
    for c, a, sign in product((1, 5, 7, 13, 35, 65, 91, 455),
                              range(39), (1, -1)):
        v = sign * c * 3**a % MOD
        if c != 1 or a:
            for h in TWO:
                even.add(v * 2**h % MOD)
        if c == 1 or (a == 0 and c in P) or (a and c == 455):
            continue
        if all(abs(centered(v, p)) <= bound
               for p, bound in ((5, 1), (7, 2), (13, 3))):
            odd.add(v)

    rows = set()
    for A in combinations_with_replacement(sorted(odd), 3):
        if any(gcd(x, y, 1365) == 1 for x, y in combinations(A, 2)):
            continue
        b = -(1+sum(A)) // 2
        for shift in (b, b + MOD//2):
            E = tuple((v+shift) % MOD for v in A)
            if not all(v in even for v in E):
                continue
            if any(gcd(v, w, 1365) == 1 for v, w in product(A, E)):
                continue
            if any(sum(centered(v, p)**2 for v in A+E) > p-1 for p in P):
                continue
            rows.add(tuple(centered(v, MOD) for v in A+E))
    assert rows == {(195, 819, -105, -260, 364, -560)}, rows
    other = set()
    for c, a, b in product((1, 7, 13, 91), TWO, range(39)):
        x = c * 2**a * 3**b
        if (c != 1 or b) and gcd(819, x) > 1 and signed5(x):
            other.add(signed5(x) % MOD)
    assert all((1-819-364-x) % MOD not in other for x in other)
    print("Five primes     residues 1    packet survivors 0")


def double_five():
    per = 60
    modulus = 16*9*7*gcd(2**per-1, 3**per-1, 7**per-1)
    powers = {3: range(1, per+2), 7: range(1, per+1)}
    for p, offset in ((2,4), (3,2), (7,1)):
        assert (p**(per+offset)-p**offset) % modulus == 0

    def terms(base, prime):
        return {signed5(base * prime**i) % modulus for i in powers[prime]} - {0}

    odd = set().union(*(terms(3**i, 7) for i in powers[3]))
    for p, q in ((3,7), (7,3)):
        for a in range(3, per+5):
            pair = terms(2**(a-1), p)
            for b in ((2,3) if a == 3 else (a,)):
                alone = terms(2**b, q)
                assert not any((1-2*y-z) % modulus in odd
                               for y in pair for z in alone)
    print("Doubled five   no signed solution")


def three_packets():
    def packet7(t):
        for i, j, c in product(range(40), range(39), (1, 5, 13, 65)):
            d = 2**i*3**j*c
            support = gcd(d, 390)
            if support in (1, 2, 3, 5, 13):
                continue
            a, b, h = centered(-t*d, 7), centered(-d, 5), centered(-d, 13)
            if abs(a) == 1 and abs(b) <= 1 and t*h*h <= 12:
                yield (d % MOD, a, b, h, support)

    fixed = list(packet7(1))
    index = defaultdict(list)
    for f in fixed:
        index[f[0]*f[1] % MOD].append(f)
    hits = set()
    for x, y in product(packet7(2), fixed):
        if gcd(x[4], y[4]) == 1:
            continue
        for z in index.get((1-x[0]*x[1]-y[0]*y[1]) % MOD, ()):
            slots = x, y, z
            if gcd(x[4], y[4], z[4]) != 1:
                continue
            if gcd(x[4], z[4]) == 1 or gcd(y[4], z[4]) == 1:
                continue
            if sum(bool(a[2]) for a in slots) != 1:
                continue
            if any(sum(a[1]*a[i] for a in slots) != -1 for i in (2, 3)):
                continue
            if 2*x[3]**2 + y[3]**2 + z[3]**2 > 12:
                continue
            hits.add((x[:4], *sorted((y[:4], z[:4]))))
    assert hits == {((144, -1, 1, -1), (260, -1, 0, 0), (405, 1, 0, -2))}

    def extra(exponents):
        for i, j, c in product(exponents, range(39), (7, 91)):
            x = 2**i*3**j*c
            b, h = centered(-x, 5), centered(-x, 13)
            if gcd(x, 144) > 2 and abs(b) == 1 and h*h <= 6:
                yield x, b, h
    for (x, a, b), (y, c, d) in product(extra((0,)), extra(TWO)):
        assert a*b+c*d != 1 or b*b+d*d > 6 or (a*x+c*y+287) % MOD
    print("Three packets   one proper triple   survivors 0")


def verify():
    three_packets()
    double_five()
    packets57()
    rare_four()
    rare_five()


if __name__ == "__main__":
    verify()
