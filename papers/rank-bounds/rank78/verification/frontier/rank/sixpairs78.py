"""Exact verifier for sq:sixpairs78. Run with assertions enabled."""
from collections import defaultdict
from pathlib import Path
import os
import subprocess
import tempfile
from math import gcd, prod
from itertools import product
from functools import cache

def val(x, p):
    t = 0
    while x % p == 0:
        t += 1
        x //= p
    return t

@cache
def modulus(bases, n):
    A = [b ** n - 1 for b in bases]
    h = {p: min((val(x, p) for x, b in zip(A, bases) if b != p)) for p in bases}
    L = prod((p ** h[p] for p in bases)) * gcd(*A)
    for r in bases:
        assert pow(r, n + h[r], L) == pow(r, h[r], L)
    return (L, h)
CASES = ((5, 13, 7), (7, 17, 5), (11, 13, 5))

def lifts(bases, n, old):
    L, h = modulus(bases, n)
    g = modulus(bases, old)[1] if old else {}
    if old:
        assert L % modulus(bases, old)[0] == n % old == 0

    def step(p, j, lo=1):
        if old:
            return (j,) if j < g[p] else range(j, n + h[p], old)
        return range(lo, n + h[p])
    return (L, h, step)

def odd(C, n, old=None, rows=None):
    """Enumerate the odd triples sharing the two prime exponents."""
    p, q, s = C
    bases = (3, p, q)
    L, h, step = lifts(bases, n, old)
    assert L % (3 * p * q * s) == 0 and min(h.values()) >= 1
    if rows == None:
        A = [-s, -1, 1, s]

        def vals(r, c):
            return (0, 1) if 2 * abs(c) > r else (0,)
        rows = ((None, None, None, None, c, d, e, i, j, u, v) for c, d, e in product(A, repeat=3) for i in vals(p, c) for j in vals(q, c) for u in vals(p, e) for v in vals(q, d) if min(abs(c), abs(d), abs(e)) == 1)

    def ok(x):
        return ((x + s // 2) % s - s // 2) ** 2 <= s - 3

    def terms(t0, c, z, r):
        for t in step(3, t0):
            if t < h[3] and 2 * abs(c) * 3 ** t <= r * r:
                continue
            x = pow(3, t, L) * c * z % L
            if x % r == r - 1 and ok(x):
                yield (t, x)
    out = []
    for a0, b0, r0, t0, c, d, e, i, j, u, v in rows:
        X = {}
        for a in step(p, a0):
            U = pow(p, a if i else 2 * a + 1, L)
            V = pow(p, a if u else 2 * a + 1, L)
            Z = defaultdict(list)
            for t, x in terms(t0, e, V, q):
                Z[x].append(t)
            X[a] = (U, Z)
        Y = {}
        for b in step(q, b0):
            U = pow(q, b if j else 2 * b + 1, L)
            V = pow(q, b if v else 2 * b + 1, L)
            Y[b] = (U, list(terms(r0, d, V, p)))
        for a, (x, Z) in X.items():
            for b, (y, T) in Y.items():
                A = c * x * y % L
                if A % 3 != 2 or not ok(A):
                    continue
                for r, B in T:
                    if r < h[3] and 2 * abs(d) * 3 ** r <= p ** (a + 1):
                        continue
                    for t in Z.get((-1 - A - B) % L, ()):
                        if t < h[3] and 2 * abs(e) * 3 ** t <= q ** (b + 1):
                            continue
                        out.append((a, b, r, t, c, d, e, i, j, u, v))
    return out

def degree(P, v, L):
    return v[-1] * prod((pow(r, e, L) for r, e in zip(P, v))) % L

def good_shape(C, P, h, d, v):
    """Refined odd restrictions at the longer periods."""
    p, q, s = C
    u, t, i, j, c = v
    for r, e, w, z in ((p, i, q, j), (q, j, p, i)):
        if d == r and u == 0 and (t < h[3]) and (2 * abs(c) * 3 ** t <= r ** 2):
            return False
        if e and d != s and (u == 0):
            if e % 2 and (e >= 3 or e >= h[r]):
                continue
            if 2 * abs(c) <= r or ((c * pow(3, t, r) * pow(w, z, r) + r // 2) % r - r // 2) ** 2 > r:
                return False
    return True

def init(C, n, m, A, T):
    """All exponent representations at the last period returned by C++."""
    p, q, s = C
    P = (2, 3, p, q)
    L, h = modulus(P, n)
    R = L >> h[2]
    U = [defaultdict(set) for i in range(6)]

    def Dx(i, r):
        return (2 * r[i] - 1 - sum(r)) % L

    def ex(d, b, even):
        if d == b:
            return (0,)
        lo = 0 if m == b and (d == s or even) else 1
        return range(lo, n + max(h[b], 1))
    for i, d in enumerate(A):
        B = defaultdict(list)
        X = set()
        for t in T:
            X.add(t[i])
            E = Dx(i, t)
            for u in range(1, n + h[2]):
                if min(val(E or L, 2), h[2]) != min(h[2], u + 1):
                    continue
                B[E * pow(2, -u - 1, R) % R].append((u, E))
        S = (1, -1) if d == s else (s, -s, 1, -1) if m == s else (s, -s)
        H = [[(k, pow(b, k, L)) for k in ex(d, b, True)] for b in (3, p, q)]
        for (a, x), (b, y), (c, z) in product(*H):
            Y = x * y * z % L
            for k in S:
                zz = Y * k % L
                if zz in X:
                    v = (0, a, b, c, k)
                    if good_shape(C, P, h, d, v):
                        U[i][zz].add(v)
                if zz % R in B:
                    for u, E in B[zz % R]:
                        if (zz << u + 1) % L == E:
                            U[i + 3][E].add((u, a, b, c, k))
    return U

def lift(C, m, n, old, T, U):
    """Lift all exponent representations, preserving all previous residues."""
    p, q, s = C
    P = (2, 3, p, q)
    A = [d for d in (3, p, q, s) if d != m]
    L, h = modulus(P, n)
    H, g = modulus(P, old)
    assert L % H == 0 and n % old == 0
    if U is None:
        U = init(C, old, m, A, T)
    D = [{} for i in range(6)]

    def opts(i, r):
        if r in D[i]:
            return D[i][r]
        R = defaultdict(set)
        for v in U[i].get(r, ()):
            V = [(x,) if x == 0 or x < g[b] else range(x, n + h[b], old) for x, b in zip(v, P)]
            for u in product(*V):
                w = (*u, v[-1])
                x = degree(P, w, L) * (2 if i >= 3 else 1) % L
                assert x % H == r
                if good_shape(C, P, h, A[i % 3], w):
                    R[x].add(w)
        D[i][r] = R
        return R
    out = set()
    V = [defaultdict(set) for _ in range(6)]
    visits = 0
    for t in T:
        O = [opts(i, t[i]) for i in range(3)]
        if not all(O):
            continue
        E = [opts(i + 3, (2 * t[i] - sum(t) - 1) % H) for i in range(3)]
        if not all(E):
            continue
        visits += prod(map(len, O))
        for a, b, c in product(*O):
            if (a - b - c - 1) % L not in E[0] or (b - a - c - 1) % L not in E[1] or (c - a - b - 1) % L not in E[2]:
                continue
            r = (a, b, c)
            out.add(r)
            for i, x in enumerate(r):
                e = (2 * x - sum(r) - 1) % L
                V[i][x].update(O[i][x])
                V[i + 3][e].update(E[i][e])
    print(C, m, n, 'input', len(T), 'visits', visits, 'surviving', len(out), flush=True)
    return (out, V)

def first():
    """Compute the initial matched pairs in a temporary directory."""
    with tempfile.TemporaryDirectory() as tmp:
        source = Path(__file__).with_suffix('.cpp')
        exe = Path(tmp) / 'sixpairs'
        extra = ['-fsanitize=undefined', '-fno-sanitize-recover=all'] if os.getenv('RANK_SANITIZE') else []
        subprocess.run([os.environ.get('CXX', 'g++'), '-O3', '-std=c++17', *extra, source, '-o', exe], check=True)
        result = subprocess.run([exe], text=True, capture_output=True, check=True)
    counts = {}
    data = defaultdict(set)
    for line in result.stdout.splitlines():
        kind, *parts = line.split()
        p, q, s, m, n, *fields = map(int, parts)
        C = (p, q, s)
        assert C in CASES and m in (*C, 3)
        L, _ = modulus((2, 3, p, q), n)
        assert L == {12: 65520, 48: 4455360, 60: 6814407600, 144: 685933859520}[n]
        if kind == 'C':
            trials, length = fields
            assert ((C, m), n) not in counts
            counts[(C, m), n] = length
            print(C, 'skip', m, 'period', n, 'tests', trials, 'remaining', length)
        else:
            assert kind == 'R' and len(fields) == 3
            assert n == (144 if q == 17 else 60)
            assert all((0 <= a < L for a in fields))
            data[C, m].add(tuple(fields))
    for C in CASES:
        for m in (3, *C):
            steps = (12, 48, 144) if C[1] == 17 else (12, 60)
            for n in steps:
                assert ((C, m), n) in counts
            assert len(data[C, m]) == counts[(C, m), steps[-1]]
            yield (C, m, steps[-1], data[C, m])

def verify():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for C, periods in zip(CASES, ((12, 60), (48, 240, 720, 2160), (60,))):
        old = rows = None
        for n in periods:
            rows = odd(C, n, old, rows)
            old = n
            print(C, 'odd period', n, 'remaining', len(rows), flush=True)
        assert not rows
    for C, m, n, T in first():
        U = None
        for z in [3, 3, 13] if C[0] == 5 else [3, 3, 17] if C[0] == 7 else [3]:
            if not T:
                break
            T, U = lift(C, m, n * z, n, T, U)
            n *= z
        assert not T
    print('All three two-sparse-prime exclusions passed.')
if __name__ == '__main__':
    verify()
