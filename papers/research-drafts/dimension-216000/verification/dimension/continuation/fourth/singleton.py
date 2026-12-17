"""Exact proof that a principal block at v_7 = 4 cannot contain a high singleton."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt
import sys

from five import matrices
from singleton_mod import dot, progressions


if not __debug__:
    raise RuntimeError("Run without -O so all checks are enabled")


@lru_cache(None)
def gram_rows(cost, U):
    choices = []

    def search(row, remaining, target):
        i = len(row)
        if target*target > remaining*dot(U[i:], U[i:]):
            return
        if i == len(U):
            if remaining == target == 0:
                choices.append(row)
            return
        for x in range(-isqrt(remaining), isqrt(remaining)+1):
            search(row+(x,), remaining-x*x, target-x*U[i])

    search((), cost, 0)
    return choices


def gram(G, U):
    def search(rows):
        i = len(rows)
        if i == len(G):
            return True
        for v in gram_rows(G[i][i], U):
            if any(v[j-1] > v[j] and U[j-1] == U[j] and all(
                    r[j-1] == r[j] for r in rows) for j in range(1, len(U))):
                continue
            if all(dot(r, v) == G[i][j] for j, r in enumerate(rows)):
                if search(rows+[v]):
                    return True
        return False

    return search([])


def feasible_phase(C, n, t):
    G = []
    for i in range(len(C)-1):
        row = []
        for j in range(len(C)-1):
            f, r = divmod(C[i][j]+t[i]*n[j]*t[j], 7)
            assert r == 0
            row.append(n[i]*(7*(i == j)-f))
        G.append(row)
    return gram(G, (2, 1, 1, 1)) or gram(G, (1,)*7)


def minimum_gcd(n, i, j):
    return 4 if n[i] == 1 or n[j] == 1 else 2


def vacuum_order(C, K, i, j):
    # If g divides d_i,d_j, also z_i,z_j vanish modulo g.
    # Express the vacuum equation in the span of the two zero equations.
    R = [k for k in K if k != i and k != j]
    A, B, V = ([C[a][k] for k in R] for a in (i, j, 0))
    # In every generated matrix A[0] is nonzero modulo seven.
    a, b, v = A[0], B[0], V[0]
    assert a % 7
    W = [x*a-y*b for x, y in zip(B, A)]
    Z = [x*a-y*v for x, y in zip(V, A)]
    k = next((k for k, x in enumerate(W) if x), None)
    if k is None:
        return 0 if any(Z) else abs(a)//gcd(a, v)
    w, z = W[k], Z[k]
    if any(x*z != y*w for x, y in zip(W, Z)):
        return 0
    return abs(a*w)//gcd(a*w, v*w-b*z, z*a)


def support(C, n, K):
    for i, j in combinations(range(1, len(C)), 2):
        g = vacuum_order(C, K, i, j)
        if g:
            while g % 7 == 0:
                g //= 7
            if g < minimum_gcd(n, i, j):
                return False
    return True


def det(A):
    # Fraction-free elimination, with the empty determinant equal to one.
    if not A:
        return 1
    n = len(A)
    sign = previous = 1
    for j in range(n-1):
        if not A[j][j]:
            k = next((k for k in range(j+1, n) if A[k][j]), None)
            if k is None:
                return 0
            A[k], A[j] = A[j], A[k]
            sign = -sign
        pivot = A[j][j]
        for k in range(j+1, n):
            for i in range(j+1, n):
                a, b = divmod(A[k][i]*pivot-A[k][j]*A[j][i], previous)
                assert not b
                A[k][i] = a
        previous = pivot
    return sign*A[-1][-1]


def coefficients(C):
    # For any selected support, taking submasks yields all needed minors.
    data = []
    for mask in range(1 << (len(C)-1)):
        J = [0]+[i for i in range(1, len(C)) if mask >> (i-1) & 1]
        X = [[C[i][j] for j in J] for i in J]
        a = [det([row[:] for row in X])]
        for i in range(1, len(C)):
            a.append(det([[C[i][j] for j in J]]+[row[:] for row in X[1:]]))
        a.append(det([row[1:] for row in X[1:]]))
        data.append(a)
    return data


def corners(data, mask, box):
    rows = []
    s = mask
    while True:
        rows.append(data[s])
        if s == 0:
            break
        s = (s-1) & mask
    for j, (b, c, step) in enumerate(box):
        bit = 1 << j
        for k in range(len(rows)):
            if not k & bit:
                x, y = rows[k], rows[k+bit]
                rows[k] = [b*r+s for r, s in zip(x, y)]
                rows[k+bit] = [c*r-s for r, s in zip(x, y)]
    return rows


def floor_interval(A, n, t, stats):
    """Test the corner bounds if the determinant has constant strict sign."""
    if all(x[0] < 0 for x in A):
        A = [[-y for y in x] for x in A]
    elif any(x[0] <= 0 for x in A):
        return True
    for i in range(len(n)-1, 0, -1):
        limit = 20 if n[i] == 1 else 6
        if all(abs(x[i]) < limit*x[0] for x in A):
            stats['size'] += 1
            return False
        l = min(-((t[i]*x[0]-t[0]*x[i])//(7*x[0])) for x in A)
        u = max((t[0]*x[i]-t[i]*x[0])//(7*x[0]) for x in A)
        if l > u:
            stats['residue'] += 1
            return False
    l = min(-((-x[-1])//x[0]) for x in A)
    u = max(x[-1]//x[0] for x in A)
    if l > u:
        stats['integer'] += 1
        return False
    return True


def last(A, j, n, b, c, step):
    """Return possible values of h_j from the final linear determinant."""
    p, q = [], []
    for u, v in zip(*A):
        k, r = divmod(u+v, b+c)
        assert not r
        p.append(k)
        q.append(v-c*k)
    assert p[j] == 0
    if p[0] == 0:
        if q[0] == 0:
            assert any(q[k] for k in range(1, len(q)) if not p[k])
        else:
            w = 20 if n[j] == 1 else 6
            assert q[j] % q[0] or abs(q[j]) < w*abs(q[0]), (j, b, c, step, p, q)
        return
    if q[j] == 0:
        h, rem = divmod(-q[0], p[0])
        if not rem and (h <= -b or h >= c) and (h-c) % step == 0:
            assert any(x*h+y for x,y in zip(p,q)), (j, b, c, step, p, q)
        return
    # Normalize (a + e*h_j) d_j = f so gcd(a,e)=1.
    g = gcd(p[0], q[0])
    if q[j] % g:
        return
    a, e, f = q[0]//g, p[0]//g, q[j]//g
    D = abs(e)
    small = isqrt(abs(f))
    for inverse in (False, True):
        r = f*pow(a, -1, D) if inverse else a
        for s in range(-small+(r+small) % D, small+1, D):
            if not s or f % s:
                continue
            den = f//s if inverse else s
            if inverse and abs(den) <= small:
                continue
            h, rem = divmod(den-a, e)
            if rem or -b < h < c or (h-c) % step:
                continue
            yield h, [x*h+y for x, y in zip(p, q)]


def split(A, j, b, c, step):
    bit = 1 << j
    X, Y, Z = [], [], [None]*len(A)
    for k, x in enumerate(A):
        if k & bit:
            continue
        y = A[k+bit]
        X.append(x)
        Y.append(y)
        delta = []
        for u, v in zip(x, y):
            k0, r = divmod(u+v, b+c)
            assert not r
            delta.append(k0*step)
        Z[k] = [u+v for u, v in zip(x, delta)]
        Z[k+bit] = [u+v for u, v in zip(y, delta)]
    return X, Y, Z


def explore(C, n, t, data, mask, K, progression, stats, exceptions):
    box = [(s-r, r or s, s) for r, s in progression]
    stack = [(corners(data, mask, box), K[1:], box, [0]*len(n))]
    while stack:
        A, L, B, h = stack.pop()
        stats['boxes'] += 1
        if not floor_interval(A, n, t, stats):
            continue
        if not L:
            x = A[0]
            assert x[0] and all(a % x[0] == 0 for a in x)
            d = [u//x[0] for u in x[:-1]]
            z = [x[-1]//x[0]] + [h[i]*d[i] for i in range(1, len(n))]
            assert [dot(row, z) for row in C] == d
            if any(gcd(d[i], d[j]) < minimum_gcd(n, i, j)
                   for i, j in combinations(range(1, len(n)), 2)):
                stats['gcd'] += 1
                continue
            stats['exceptions'] += 1
            low = tuple(sorted((d[i], z[i]) for i in range(1, len(n)-1)
                               for _ in range(n[i])))
            exceptions.add((low, d[-1], z[-1], z[0]))
            d[-1] *= 7
            assert d[-1] % 43 == 0 and C[-1][0] % 43
            assert all((z[i]-d[i]*z[0]) % 43
                       for i in range(1, len(n)) if d[i] % 43)
            continue
        if len(L) == 1:
            stats['linear'] += 1
            for value, x in last(A, L[0], n, *B[0]):
                assigned = h[:]
                assigned[L[0]] = value
                stack.append(([x], [], [], assigned))
            continue

        def score(j):
            bit = 1 << j
            b, c, _ = B[j]
            impact = max(abs(x[0]*c-A[k+bit][0]*b)
                         for k, x in enumerate(A) if not k & bit)
            return Fraction(impact, b+c)

        j = max(range(len(L)), key=score)
        b, c, step = B[j]
        stats['split'] += 1
        stats['largest split'] = max(stats['largest split'], b, c)
        X, Y, Z = split(A, j, b, c, step)
        stack.append((Z, L, B[:j]+[(b+step, c+step, step)]+B[j+1:], h))
        for row, value in ((X, -b), (Y, c)):
            assigned = h[:]
            assigned[L[j]] = value
            stack.append((row, L[:j]+L[j+1:], B[:j]+B[j+1:], assigned))


# These masks use separate arguments in the text.
HAND = {
    50: (86, 108), 53: (107, 115), 112: (120,), 125: (94, 110),
    181: (107, 110, 115, 118),
}

# These masks use the transport and prime tests before the interval test.
MODULAR = {
    10: (94, 109, 115), 50: (94, 109, 113, 120), 52: (122,), 53: (122,),
    112: (117, 122), 114: (92, 94), 115: (92, 94, 103, 107, 118, 122),
    201: (58,),
}


def verify(filename):
    stats = Counter()
    exceptions = set()
    for number, C in enumerate(matrices(filename, True, 7)):
        # The last row from matrices() is divided by 7.  A singleton high
        # orbit is identified by t_0 = 7^-1 C_{0H} = C_{H0}.
        if C[0][-1] != 7*C[-1][0]:
            continue
        stats['matrices'] += 1
        t = [row[-1]//7 for row in C[:-1]] + [-1]
        n = [C[-1][i]//t[i] for i in range(len(C)-1)] + [1]
        assert all(n[i]*t[i] == C[-1][i] for i in range(len(C)-1))
        if not feasible_phase(C, n, t):
            continue
        stats['phase'] += 1
        if number in HAND:
            assert len(n) == 8 and all(x == 1 for x in n) and all(x == 1 for x in t[:-1])
            print('hand matrix', number)
            for row in C:
                print(*row)
        data = coefficients(C)
        for mask in range(len(data)):
            K = [0]+[i for i in range(1, len(C)) if mask >> (i-1) & 1]
            stats['supports'] += 1
            if not support(C, n, K):
                stats['vacuum'] += 1
                continue
            if mask in HAND.get(number, ()):
                stats['hand'] += 1
                continue
            if mask in MODULAR.get(number, ()):
                count, classes = progressions(C, K, n)
                print('prime test', number, mask, 'pairs', count, 'classes', len(classes), flush=True)
                stats['modular'] += 1
                stats['classes'] += len(classes)
            else:
                stats['direct'] += 1
                classes = [[(0, 1)]*(len(K)-1)]
            for progression in classes:
                explore(C, n, t, data, mask, K, progression, stats, exceptions)
    print('counts', sorted(stats.items()))
    for example in sorted(exceptions):
        print('exception', example)
    assert stats['hand'] == sum(map(len, HAND.values()))
    assert stats['modular'] == sum(map(len, MODULAR.values()))


if __name__ == '__main__':
    verify(sys.argv[1])
