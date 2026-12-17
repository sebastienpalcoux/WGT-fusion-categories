"""Proper signs and small multiplicity with a sparse five and one seven-packet."""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import gcd, lcm, isqrt, prod
from powers78 import large, small, coefficients


def accepts(x):
    return x.m <= 3 and x.S == (2, 3, 5, 7) and x.J == {7: 1} and x.sparse == {5}


def exclusion(x):
    if not accepts(x):
        return
    if x.m == 3 or x.exact and min(x.low[:2]) <= 8:
        return "smallm79"
    if x.digit[2] > (1, 2, 3)[x.m]:
        return "smallm79"


def parts(x):
    if not accepts(x):
        return
    assert not x.exact and x.m <= 2
    if x.m == 0:
        ranges = [(38, 9, 3, 1)]
    else:
        ranges = [(51, 9, 3, 2), (9, 15, 3, 2)]
        if x.m == 2:
            ranges.append((120, 22, 5, 3))
    rows = []
    for a, b, g, n in ranges:
        if n < x.digit[2]:
            continue
        y = list(x.row)
        y[x.start:x.start+3] = a, b, g
        y[x.start+6] = n
        rows.append(tuple(y))
    assert rows
    return tuple(rows)


def sign(y):
    assert y % 7 in (1, 6)
    return 1 if y % 7 == 1 else -1


def denoms(bound):
    """Allowed y=b/7 up to bound, suppressing the impossible five-part 5."""
    a = 1
    while a <= bound:
        u = a
        while u <= bound:
            v = u
            while v <= bound:
                if v >= 6 and v % 7 in (1, 6):
                    yield v
                v *= 25 if v == u else 5
            u *= 3
        a *= 2


def short_signs():
    bound = 2000
    Y = sorted(denoms(100776960000 * bound**16))
    hits = Counter()
    counts = [0]*7

    def visit(row, A, D):
        k = len(row)
        counts[k] += 1
        if k == 6:
            assert abs(A) == 1
            if D % (4*9*125):
                return
            if (D // row[-1]) ** 6 <= 7**5 * D:
                return
            if any(D // lcm(x, y) <= 3 for x in row for y in row):
                return
            U, g = D, 0
            while U % 5 == 0:
                U //= 5
                g += 1
            if g % 2 == 0:
                return
            C = pow(-7*U*A, -1, 5**g)
            if C not in coefficients(5, g-2):
                return
            hits[D, A, C] += 1
            return
        lo = row[-1] if row else 6
        hi = (7-k) * D // abs(A) if k else bound
        if k == 5:
            lo = max(lo, D // (abs(A)+1))
        for y in Y[bisect_left(Y, lo):bisect_right(Y, hi)]:
            h = gcd(D, y)
            T = A * (y//h) + sign(y) * (D//h)
            assert T
            if k < 5 or abs(T) == 1:
                visit(row+(y,), T, D*(y//h))

    visit((), 0, 1)
    print("Small denominators", counts, dict(hits))
    assert set(hits) == {(2**8 * 3**8 * 125, 1, 2)}


def moments(row, M):
    """x is the unique smallest absolute signed degree on H7."""
    x = min(map(abs, row))
    assert row.count(x)+row.count(-x) == 1 and x*x < M
    assert sum(row) == 1
    sets = []
    for i, d in enumerate(row):
        step = x // gcd(x, d)
        q = gcd(*(e for j, e in enumerate(row) if i != j))
        assert gcd(q, d) == 1
        sets.append(range(lcm(step, q), (2*x+6)//7, lcm(step, q)))
    order = sorted(range(6), key=lambda i: len(sets[i]))
    I = order[:-2]
    i, j = order[-2:]
    d, e = row[i], row[j]
    assert d+e
    for z in product(*(sets[k] for k in I)):
        u = -sum(row[k]*a for k, a in zip(I, z))
        v = -sum(row[k]*a*a for k, a in zip(I, z))
        D = (d+e)*v-u*u
        if D % (d*e):
            continue
        D //= d*e
        if D < 0 or isqrt(D)**2 != D:
            continue
        for delta in {isqrt(D), -isqrt(D)}:
            if (u-e*delta) % (d+e):
                continue
            h = (u-e*delta)//(d+e)
            if h not in sets[i] or h+delta not in sets[j]:
                continue
            w = dict(zip(order, z+(h, h+delta)))
            for t in range(3, 7):
                v = (-1)**(t+1)*sum(a*w[k]**t for k, a in enumerate(row))
                if v:
                    assert v < 0 or v % (M//7) or 7**(t-1)*v > x**t
                    break
            else:
                raise AssertionError("No nonzero moment")


def digits(C):
    out = []
    while C:
        out.append(C % 25)
        C //= 25
    return out


def check_small(a, b, g, C, s):
    """A signed three-against-three match at a specified M."""
    P = 5**g
    M = 7*2**a*3**b*P
    z = digits(C)
    B = 5**((g+1)//2 + 1 - len(z))
    cap = 2*C*P-C*C-4*z[-1]*(P//B)**2
    # Each leading digit unit supplies at least four pure positions.
    assert 0 < 4*cap < P*P
    terms = []
    for i, j, h in product(range(a+1), range(b+1), range(g+1)):
        u = 5**h
        y = 2**i * 3**j * u
        d = M // (7*y)
        if 1 < u < B or y < 6 or y % 7 not in (1, 6):
            continue
        if d**6 <= 7**4*M:
            continue
        v = pow(7*y//u, -1, u)
        if 2*v > u:
            v -= u
        v *= P//u
        if v*v <= cap:
            terms.append((-s*sign(y)*d, sign(y)*v, v*v))
    table = defaultdict(list)
    count = 0
    for T in combinations_with_replacement(range(len(terms)), 3):
        x, y, z = [terms[i] for i in T]
        if x[2]+y[2]+z[2] > cap:
            continue
        if min(gcd(x[0], y[0]), gcd(y[0], z[0]), gcd(x[0], z[0])) <= 3:
            continue
        u = x[0]+y[0]+z[0]
        v = x[1]+y[1]+z[1]
        for U in table.get((1-u, -C-v), ()):
            if U[-1] > T[0]:
                continue
            A = [terms[i] for i in U+T]
            if sum(x[2] for x in A) > cap:
                continue
            row = tuple(x[0] for x in A)
            if any(gcd(d, e) <= 3 for d in row for e in row):
                continue
            count += 1
            moments(row, M)
        # The same triple cannot be matched to itself since the target
        # signed degree sum is one.
        table[u, v].append(T)
    print("Exact", a, b, g, C, s, "terms", len(terms), "moment tests", count)
    return count


def lowpairs():
    assert large(5, 7) > 2**80 and not small(5, 7, 9)
    assert (3**119*5**7)**5 < 2**1100
    rows = []
    for g in (3, 5, 7):
        P = 5**g
        K = P*7
        tab = defaultdict(list)
        for b in range(2, 1100):
            tab[pow(3, b, K)].append(b)
        for C in coefficients(5, g-2):
            for a in range(2, 1100):
                j = pow((C*7+P)*2**a, -1, K)
                for s in (1, -1):
                    for b in tab[s*j % K]:
                        if min(a, b) >= 120:
                            continue
                        T = 2**a, 3**b, P
                        N = prod(T)
                        if all((N//t)**5 > 7**5*t for t in T):
                            rows.append((a, b, g, C, s))
    return rows


def weights():
    F = Fraction
    w = F(1, 64)
    def c(b):
        return w - F(1, b*b)
    R = []
    assert 2*c(6)+c(12) < 0
    for m in range(4):
        u = F(1, 10**8)+F(m, 16)+F(1, 7)+(70-m)*w-1
        u -= 6*c(42)+2*c(6)+c(12)+(m >= 2)*(c(36)+c(500))
        assert u < 20*c(25)
        if m <= 2:
            assert u < min(5*d*c(25)+4*(4-d)*c(125) for d in range(1, 5))
        R.append(u-6*(c(14001)-c(42)))
    B = min(c(243), 4*(c(6)+c(486)))
    H = min(4*c(32), c(32)+B)
    assert R[2]-B < 15*c(25)
    assert R[1]-H+c(12) < min(5*d*c(25)+4*(3-d)*c(125) for d in range(1, 4))
    assert R[0]-H+c(12) < min(10*c(25), 6*c(25)+4*c(125))
    assert R[0]-H+c(12) < 5*c(25)+8*c(125)
    print("Balances", R, "bonuses", B, H)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    weights()
    rows = lowpairs()
    print("CRT tuples", len(rows))
    checked = []
    for a, b, g, C, s in sorted(rows):
        z = digits(C)
        n = sum(z)
        if n > 3 and a > 3:
            continue
        if min(a, b) <= 8:
            checked.append(((a, b, g, C), check_small(a, b, g, C, s)))
            continue
        if n == 1:
            assert a >= 38 and b >= 9
        if n == 2:
            assert a >= 51 or b >= 15
        if n == 3 and z[-1] < 3:
            assert g >= 5 and a >= 120 and b >= 22
    assert checked == [((2, 8, 3, 3), 0), ((3, 15, 3, 3), 1),
                       ((4, 22, 3, 3), 0), ((8, 8, 3, 2), 12),
                       ((16, 6, 5, 3), 0), ((37, 4, 3, 1), 0)]
    short_signs()


if __name__ == "__main__":
    verify()
