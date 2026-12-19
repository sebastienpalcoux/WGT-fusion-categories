"""Rank-one projection check and final slide for the Monster.
Run with assertions enabled. Requirements: Python 3.11+, SymPy and
python-flint, tested with versions 1.14.0 and 0.9.0. The character
data are the first six ordinary rows and centralizer orders of M from
GAP CTblLib 1.3.11. Identification of those inputs is external.
No GAP installation is required.
"""

import sympy as sp
from flint import fq_default_ctx, fmpz_mod_poly_ctx
from flint import (
    fmpq as Q,
    fmpq_poly as F,
    fmpq_mat as Mat,
    fmpq_mpoly_ctx as ctx,
    nmod_poly as M,
)
from math import prod, lcm
from functools import cache
from itertools import combinations, product
from collections import defaultdict

N = [1, 196883, 21296876, 842609326, 18538750076, 19360062527]
d = N[1]
J = Q(1, 4 * d * (d - 1) ** 2)
C = Q(d + 1, 4 * d * (d - 1))
A = Q(1, d * (d - 1))
vc = Q(6699348, 3275449739107)


def points(k):
    return (
        [(i, j, k - i - j) for i in range(k + 1) for j in range(k - i + 1)]
        if k >= 0
        else []
    )


def add(t, u):
    return tuple(a + b for a, b in zip(t, u))


def basiseq():
    R = ctx.get(("a", "b", "c", "v"))
    a, b, c, v = R.gens()
    T = [v, a, b, c]
    e = -sum(r * u for r, u in zip(N[1:], T)) / N[5]
    T.append(e)

    def mom(k):
        return sum(r * u**k for r, u in zip(N[1:], T))

    return [mom(2) - v, mom(3) - v * (v - C), J * v + a * c * (a + c - v + 2 * C)], R


@cache
def basis():
    # Reduce by degree in x2, x3, x4, retaining v as a parameter.
    eq, R = basiseq()
    basis = []
    lookup = {}
    for k in range(7):
        mon = points(k)
        cols = {v: i for i, v in enumerate(mon)}
        rows = []
        polys = []
        for deg, eqn in zip((2, 3, 3), eq):
            for uv in points(k - deg):
                r = [0] * len(mon)
                q = defaultdict(F)
                for t, x in eqn.terms():
                    p = add(t[:3], uv)
                    if sum(p) == k:
                        assert t[-1] == 0
                        r[cols[p]] = x
                    else:
                        for j, h in lookup[p].items():
                            q[j] = q[j] - (h * x).left_shift(t[-1])
                rows.append(r)
                polys.append(q)
        if rows:
            _, rank = Mat(rows).transpose().rref()
            ii = []
            Z = Mat(rows).transpose().rref()[0]
            for z in Z.tolist():
                if any(z):
                    ii.append(next(i for i, a in enumerate(z) if a))
            rows = [rows[i] for i in ii]
            polys = [polys[i] for i in ii]
            rr = Mat(rows).rref()[0]
            ids = [next(i for i, x in enumerate(p) if x) for p in rr.tolist()]
        else:
            ids = []
        for i, v in enumerate(mon):
            if i not in ids:
                rows.append([int(q == i) for q in range(len(mon))])
                polys.append({len(basis): F([1])})
                basis.append(v)
        assert modq(Mat(rows).det())
        for v, x in zip(mon, Mat(rows).inv().tolist()):
            red = defaultdict(F)
            for a, p in zip(x, polys):
                if not a:
                    continue
                for i, q in p.items():
                    red[i] = red[i] + a * q
            lookup[v] = {j: h for j, h in red.items() if h}
    assert len(basis) == 18 and max(map(sum, basis)) == 5

    @cache
    def reduce(q):
        if q in lookup:
            return lookup[q]
        k = next(i for i, r in enumerate(q) if r)
        w = list(q)
        w[k] -= 1
        out = defaultdict(F)
        for j, h in reduce(tuple(w)).items():
            u = list(basis[j])
            u[k] += 1
            for i, g in lookup[tuple(u)].items():
                out[i] = out[i] + g * h
        return {j: h for j, h in out.items() if h}

    mult = [[reduce(add(q, u)) for q in basis] for u in basis]
    return basis, mult, reduce


Z = F([])


class Alg:
    def __init__(self, p):
        if type(p) is Alg:
            self.e = p.e
        elif isinstance(p, dict):
            self.e = {i: h for i, h in p.items() if h}
        else:
            self.e = {0: p if type(p) == F else F([p])} if p else {}

    def __add__(self, o):
        p = self.e.copy()
        for i, h in Alg(o).e.items():
            p[i] = p.get(i, Z) + h
        return Alg(p)

    __radd__ = __add__

    def __neg__(self):
        return Alg({i: -h for i, h in self.e.items()})

    def __sub__(self, o):
        return self + -Alg(o)

    def __rsub__(self, o):
        return o + (-self)

    def __mul__(self, o):
        if type(o) != Alg:
            return Alg({i: h * o for i, h in self.e.items()})
        b, m, _ = basis()
        p = defaultdict(F)
        for i, h in self.e.items():
            for j, k in o.e.items():
                t = h * k
                for q, x in m[i][j].items():
                    p[q] = p[q] + x * t
        return Alg(p)

    __rmul__ = __mul__

    def __truediv__(self, o):
        assert type(o) is not Alg
        return self * (Q(1) / o)

    def __bool__(self):
        return bool(self.e)

    def __pow__(self, n):
        assert n >= 0
        if n == 0:
            return Alg(1)
        if n == 1:
            return self
        u = self ** (n // 2)
        return u * u if n % 2 == 0 else u * u * self

    def deg(self):
        return max(
            (sum(basis()[0][i]) + y.degree() for i, y in self.e.items()), default=-1
        )

    def den(self):
        return lcm(*(int(p.denom()) for p in self.e.values()))

    @cache
    def matrix(self):
        # Row j contains the coefficients of multiplication by this element
        # on the j-th basis monomial. Evaluation columns are right eigenvectors.
        b, m, _ = basis()
        return [
            [g.e.get(i, Z) for i in range(18)]
            for g in [self * Alg({j: F([1])}) for j in range(18)]
        ]

    def val(self, v):
        return sum(
            prod(x**k for x, k in zip(v, basis()[0][i])) * h(v[3])
            for i, h in self.e.items()
        )

    def __repr__(self):
        return str(self.e)


def base():
    _, _, red = basis()
    a, b, c = [Alg(red(t)) for t in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]
    v = Alg(F([0, 1]))
    x = [Alg(0), v, a, b, c]
    x.append(-sum(N[i] * x[i] for i in range(1, 5)) / N[5])
    assert not sum(r * t for r, t in zip(N, x))
    assert not sum(r * t * t for r, t in zip(N, x)) - v
    assert not sum(r * t**3 for r, t in zip(N, x)) - v * (v - C)
    assert not J * v + a * c * (a + c - v + 2 * C)
    return x


cx = [-Q(6003, 38762718806), -Q(1311, 46133094917), Q(3, 2362387118), vc]


# Matrices W, M, H1, Ha in this routine carry factors v, v, v and v^2.
@cache
def setting():
    x = base()
    v = x[1]
    I = list(range(6))
    E = [2, 4]

    def mat(f):
        return [[f(i, j) for j in I] for i in I]

    W = mat(
        lambda i, j: (
            v * Q(N[j], d)
            if not i * j
            else v * (int(i == j) - N[j] * A) - 2 * N[j] * x[i] * x[j]
        )
    )
    R = lambda i, j: W[i][j]
    al = [Alg(1)] + [int(i == 1) - Q(1, d - 1) - 2 * d * x[i] for i in I if i]

    def div(a, k=1):
        assert all(not h.truncate(k) for h in a.e.values())
        return Alg({i: h.right_shift(k) for i, h in a.e.items()})

    M = mat(lambda i, j: div(sum(N[t] * R(t, i) * al[t] * R(t, j) for t in I)))
    for i in I:
        assert not M[i][1] - v * N[i] * al[i] ** 2
    assert not M[2][4]
    H1 = mat(lambda i, j: N[i] * al[i] * al[j] * R(i, j))
    Hy = mat(lambda i, j: Q(N[i] * N[j], d) * al[i] * al[j])
    Ha = mat(lambda i, j: sum(R(h, i) * al[h] * M[h][j] for h in I))
    for i, j in combinations(I, 2):
        assert not Ha[i][j] - Ha[j][i]
    s2 = [sum(M[j][i] * al[j] ** 2 for j in I) for i in I]
    F = {}
    K = {}
    G = {}
    for j in [2, 3, 4, 5]:
        gp = 2 * v * N[j] * (1 + al[j])
        gq = v * N[j] * al[j] * 2 * al[1]
        gr = s2[j]
        gg = gp * gr - gq**2
        G[j] = gg
        for sign in [1, -1]:
            den = v * N[j] * (1 - al[j]) if sign == 1 else gg
            K[j, sign] = den

            def val(i, k):
                p = M[i][j] * M[k][j]
                L = M[i][j] if i == k else Alg(0)
                if sign == 1:
                    return L * den - p
                return -L * den + 2 * p * (
                    gr - gq * (al[i] + al[k]) + gp * al[i] * al[k]
                )

            F[j, sign] = {(r, u): val(r, u) for r in E for u in E}
    return locals()


@cache
def equations(s2, s4, j, sign):
    w = setting()
    al, v, F, K, Ha, Hy, H1 = [w[k] for k in ("al", "v", "F", "K", "Ha", "Hy", "H1")]
    l = 8 - j

    def t(i, k):
        return Ha[i][k] - v**2 * al[l] * Hy[i][k] - v * (al[1] - al[l]) * H1[i][k]

    def diag(i, si):
        return t(i, i) * K[i, si] * K[j, sign] - v * (
            (al[i] - al[l]) * F[i, si][i, i] * K[j, sign]
            + (al[j] - al[l]) * F[j, sign][i, i] * K[i, si]
        )

    u = diag(2, s2)
    w = diag(4, s4)
    off = t(2, 4) * K[j, sign] - v * (al[j] - al[l]) * F[j, sign][2, 4]
    delta = u * w - off**2 * K[2, s2] * K[4, s4]
    return delta, u, w, off


# Polynomial norms modulo p and exact endpoint tests over Q.
p = 1000003


def modq(x):
    return int(x.numerator) % p * pow(int(x.denominator), -1, p) % p


def md(f):
    a = pow(int(f.denom()), -1, p)
    return M([(int(c) % p * a) % p for c in f.numer()], p)


def det(A, unit):
    n = len(A)
    prev = unit
    for i in range(n - 1):
        if not A[i][i]:
            k = next((k for k in range(i + 1, n) if A[k][i]), None)
            if k == None:
                return 0 * unit
            A[i], A[k] = A[k], [-u for u in A[i]]
        b = A[i]
        c = b[i]
        for a in A[i + 1 :]:
            for j in range(i + 1, n):
                r = a[j] * c - b[j] * a[i]
                a[j], rem = divmod(r, prev)
                assert not rem
        prev = c
    return A[-1][-1]


@cache
def mdet(x):
    n = det([[md(f) for f in r] for r in x.matrix()], M([1], p))
    return n * pow(int(n.leading_coefficient()), -1, p) if n else n


def strip(f):
    if not f:
        return -1, f
    k = next(i for i, c in enumerate(f) if c)
    return k, M(list(f)[k:], p)


def endpoint(h, rev=False):
    A = h.matrix()
    b = list(map(sum, basis()[0]))
    D = h.deg()
    if rev:
        # x=1/v scaling
        A = [
            [
                (
                    F(list(A[i][j])[::-1]).left_shift(
                        D + b[i] - b[j] - A[i][j].degree()
                    )
                    if A[i][j]
                    else Z
                )
                for j in range(18)
            ]
            for i in range(18)
        ]
    loc = 0
    while A:
        n = len(A)
        L = Mat([[z[0] for z in r] for r in A])
        if L.rank() == n:
            assert modq(L.det()) != 0
            return 18 * D - loc if rev else loc
        ex = [
            min((next(k for k, r in enumerate(f) if r) for f in row if f), default=None)
            for row in A
        ]
        if sum(ex) > 0:
            A = [[f.right_shift(u) for f in row] for row, u in zip(A, ex)]
            loc += sum(ex)
            continue
        bmat = Mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
        C, _ = Mat([a + b for a, b in zip(L.tolist(), bmat.tolist())]).rref()
        r = L.rank()
        U = C.tolist()[r:]
        assert all(not any(x[:n]) for x in U)
        inds = [next(i for i, x in enumerate(row[n:]) if x) for row in U]
        assert [[row[n + i] for i in inds] for row in U] == [
            [int(i == j) for j in inds] for i in inds
        ]
        for index, row in zip(inds, U):
            assert row[n + index] == 1
            A[index] = [sum(k * f for k, f in zip(row[n:], y) if k) for y in zip(*A)]
            assert not any(t[0] for t in A[index])
    raise Exception()


def marked():
    w = setting()
    v0 = (1 - Q(1, d - 1)) / (2 * d)
    z = w["v"]
    X = w["x"]
    B = w["H1"]
    Hy = w["Hy"]
    Ha = w["Ha"]

    def t(i, j, k):
        return (
            N[i] * (z - X[i]) / (d - 1) * Hy[j][k] / d * z + N[i] * X[i] / d * B[j][k]
        )

    def u(i, j, k):
        return N[i] * X[i] / d * Ha[j][k]

    h = t(2, 4, 2) - t(4, 2, 2)
    g = u(2, 4, 2) - u(4, 2, 2)
    assert not (h * z - g)
    assert mdet(h)(modq(v0))


def null(A):
    rows = [list(r) for r in A]
    n = len(rows[0])
    piv = []
    m = 0
    for i in range(n):
        j = next((j for j in range(m, len(A)) if not rows[j][i].is_zero()), None)
        if j is None:
            continue
        rows[m], rows[j] = rows[j], rows[m]
        z = 1 / rows[m][i]
        h = rows[m] = [x * z for x in rows[m]]
        for j, w in enumerate(rows):
            if j != m and not w[i].is_zero():
                rows[j] = [x - w[i] * y for x, y in zip(w, h)]
        piv.append(i)
        m += 1
    assert m > 0
    one = rows[0][piv[0]]
    return [
        [(-rows[piv.index(i)][k] if i in piv else one * int(i == k)) for i in range(n)]
        for k in range(n)
        if k not in piv
    ]


def alternatives(s, t, h):
    u, x, y, b = equations(s, t, 3, 1)
    v, z, w, c = equations(s, t, 3, -1)
    a = equations(s, t, 5, h)[0]
    # The single-sign alternatives also imply the cleared determinant.
    return [[u, v, a], [u, x, y, b, a], [v, z, w, c, a]]


def norms():
    w = setting()
    r = strip(mdet(w["al"][3] - w["al"][5]))[1]
    assert sorted((u.degree(), m) for u, m in r.factor()[1]) == [(1, 1), (13, 1)]
    assert r(modq(vc))
    for s, t in product([1, -1], repeat=2):
        a = equations(s, t, 3, 1)[0]
        d0, d1 = {
            (1, 1): (126, 282),
            (1, -1): (138, 366),
            (-1, 1): (138, 366),
            (-1, -1): (156, 444),
        }[s, t]
        assert (endpoint(a), endpoint(a, True)) == (d0, d1)
        assert strip(mdet(a))[0] == d0 and mdet(a).degree() == d1
        for h in [1, -1]:
            for i, L in enumerate(alternatives(s, t, h)):
                y = mdet(L[0])
                for b in L[1:]:
                    y = y.gcd(mdet(b))
                target = r**3 if i == 0 else r
                if (s, t, h, i) == (-1, 1, -1, 0):
                    target *= M([-modq(vc), 1], p)
                assert strip(y)[1] == target
        print("Norm calculation", s, t, flush=True)
    b = equations(1, 1, 3, -1)[3]
    assert all(
        not (b - equations(s, t, 3, -1)[3]) for s, t in product([1, -1], repeat=2)
    )
    assert (endpoint(b), endpoint(b, True)) == (58, 204)
    h = equations(-1, 1, 3, 1)[0]
    y = mdet(h)
    assert y(modq(vc)) == 0 and y.derivative()(modq(vc))
    assert not h.val(cx)
    assert Mat([[c(vc) for c in row] for row in h.matrix()]).rank() == 17
    for f in basiseq()[0]:
        assert not f(*cx)
    return r


def exceptional(r):
    u = setting()
    e = u["al"][3] - u["al"][5]
    for q, h in r.factor()[1]:
        B = fq_default_ctx(
            modulus=fmpz_mod_poly_ctx(p)(list(map(int, q))), fq_type="FQ_NMOD"
        )

        def evalpoly(f):
            return B([int(t) for t in md(f) % q])

        @cache
        def mb(a):
            return [list(map(evalpoly, row)) for row in a.matrix()]

        E2 = mb(e**2)
        ket = null(mb(e))
        assert len(ket) == 1
        vec = [t / ket[0][0] for t in ket[0]]

        def val(f):
            return sum((evalpoly(x) * vec[i] for i, x in f.e.items()), B(0))

        assert val(e).is_zero()
        for s, t, j in product([1, -1], repeat=3):
            for L0 in alternatives(s, t, j):
                T = [row for g in L0 for row in mb(g)]
                for a in null(T):
                    assert all(
                        sum(x * y for x, y in zip(row, a)).is_zero() for row in E2
                    )
        check_residue(B, val, u)
        print("Checked the exceptional factor of degree", q.degree(), flush=True)


def check_residue(B, val, u):
    z = val(u["v"])
    I = range(6)
    a = list(map(val, u["al"]))
    X = list(map(val, u["x"]))
    M = [[val(y) / z for y in x] for x in u["M"]]

    def f(j, t, i, k):
        a0 = a[j]
        if t == 1:
            return (M[j][i] if i == k else B(0)) - M[j][i] * M[j][k] / (N[j] * (1 - a0))
        gp = 2 * N[j] * (1 + a0)
        gq = N[j] * a0 * 2 * a[1]
        gr = sum(M[j][i] * a[i] ** 2 for i in I)
        gg = gp * gr - gq**2
        return (
            -(M[j][i] if i == k else B(0))
            + 2 * M[j][i] * M[j][k] * (gr - gq * (a[i] + a[k]) + gp * a[i] * a[k]) / gg
        )

    H1 = lambda i, k: val(u["H1"][i][k]) / z
    Hy = lambda i, k: val(u["Hy"][i][k])
    Ha = lambda i, k: val(u["Ha"][i][k]) / z**2

    def Z(j, i, k):
        return N[j] * (1 - X[j] / z) / (d - 1) * Hy(i, k) / d + N[j] * X[j] / (
            d * z
        ) * (H1(i, k) - Ha(i, k))

    def H(j, s, k):
        return f(2, s, j, k) + Z(j, 2, k) - Z(2, j, k)

    for s, t in product([1, -1], repeat=2):
        for k in (2, 3):
            assert H(3, s, k) + H(5, s, k) == Hy(2, k) - H1(2, k) - f(2, s, 2, k) - f(
                4, t, 2, k
            )
        tot = Hy(3, 3) - H1(3, 3) - f(2, s, 3, 3) - f(4, t, 3, 3)
        for r3, r5 in product([1, -1], repeat=2):
            out = []
            for j, h in ((3, r3), (5, r5)):
                w = H(j, s, 2) - f(j, h, 2, 2)
                b = H(j, s, 3) - f(j, h, 2, 3)
                out.append((w, w * f(j, h, 3, 3) + b * b))
            (a3, b3), (a5, b5) = out
            assert not (a3 * b5 + b3 * a5 - a3 * a5 * tot).is_zero()


# Ordinary character data and the five-point system at the surviving tuple.
central = [
    808017424794512875886459904961710757005754368000000000,
    8309562962452852382355161088000000,
    139511839126336328171520000,
    3765617127571985163878400,
    1429615077540249600,
    272237831663616000,
    8317584273309696000,
    26489012826931200,
    48704929136640,
    8244323942400,
    1365154560000000,
    94500000000,
    774741019852800,
    2690072985600,
    481579499520,
    130606940160,
    1612431360,
    278691840,
    28212710400,
    84707280,
    792723456,
    778567680,
    143769600,
    23592960,
    12582912,
    3096576,
    56687040,
    2834352,
    887040000,
    18432000,
    12000000,
    6048000,
    480000,
    1045440,
    119439360,
    22394880,
    17418240,
    1161216,
    884736,
    483840,
    373248,
    276480,
    82944,
    23040,
    73008,
    52728,
    1128960,
    150528,
    35280,
    2721600,
    145800,
    10800,
    9000,
    12288,
    8192,
    8192,
    2856,
    34992,
    23328,
    15552,
    3888,
    3888,
    1140,
    76800,
    28800,
    24000,
    19200,
    1200,
    960,
    52920,
    6174,
    3528,
    504,
    2640,
    2112,
    552,
    552,
    6912,
    4608,
    3456,
    2304,
    1152,
    864,
    864,
    576,
    384,
    288,
    250,
    624,
    312,
    486,
    243,
    4704,
    2688,
    896,
    168,
    87,
    10800,
    7200,
    2880,
    1800,
    360,
    240,
    240,
    186,
    186,
    128,
    128,
    594,
    396,
    136,
    2100,
    70,
    1296,
    648,
    216,
    72,
    76,
    702,
    117,
    78,
    78,
    400,
    320,
    80,
    80,
    41,
    504,
    504,
    168,
    126,
    352,
    352,
    135,
    184,
    184,
    92,
    92,
    94,
    94,
    96,
    50,
    51,
    104,
    52,
    54,
    110,
    112,
    56,
    56,
    57,
    59,
    59,
    360,
    240,
    120,
    120,
    60,
    60,
    62,
    62,
    132,
    66,
    68,
    69,
    69,
    140,
    70,
    71,
    71,
    78,
    78,
    78,
    84,
    84,
    84,
    87,
    87,
    88,
    88,
    92,
    92,
    93,
    93,
    94,
    94,
    95,
    95,
    104,
    104,
    105,
    110,
    119,
    119,
]
character = [
    [
        196883,
        4371,
        275,
        782,
        53,
        -1,
        275,
        51,
        19,
        -13,
        133,
        8,
        78,
        77,
        14,
        -3,
        5,
        -1,
        50,
        1,
        35,
        11,
        -1,
        -5,
        3,
        -1,
        26,
        -1,
        21,
        5,
        -4,
        20,
        0,
        16,
        14,
        5,
        6,
        -1,
        -2,
        5,
        -3,
        13,
        1,
        -1,
        11,
        -2,
        10,
        2,
        9,
        7,
        -2,
        8,
        -1,
        3,
        -1,
        7,
        6,
        -3,
        6,
        2,
        -1,
        5,
        5,
        5,
        1,
        0,
        -3,
        2,
        4,
        5,
        -2,
        -1,
        4,
        4,
        0,
        3,
        3,
        2,
        2,
        -1,
        -2,
        -1,
        -1,
        -1,
        1,
        3,
        -1,
        3,
        3,
        2,
        2,
        2,
        2,
        2,
        -2,
        1,
        2,
        2,
        3,
        -1,
        2,
        -1,
        2,
        0,
        2,
        2,
        1,
        1,
        -2,
        1,
        2,
        0,
        1,
        2,
        -1,
        0,
        1,
        1,
        2,
        -1,
        1,
        1,
        -1,
        1,
        0,
        0,
        1,
        1,
        0,
        -1,
        0,
        0,
        0,
        1,
        -1,
        -1,
        1,
        1,
        0,
        0,
        0,
        1,
        0,
        -1,
        0,
        0,
        1,
        0,
        -1,
        -1,
        -1,
        0,
        0,
        1,
        -1,
        0,
        -2,
        0,
        -1,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        -1,
        0,
        0,
        0,
        -1,
        -1,
        -1,
        -2,
        -1,
        -1,
        -1,
        0,
        0,
        -1,
        -1,
        -1,
        -1,
        0,
        0,
        0,
        0,
        -1,
        -1,
        0,
        -1,
        -1,
        -1,
    ],
    [
        21296876,
        91884,
        -2324,
        7889,
        -130,
        248,
        1772,
        -52,
        -20,
        12,
        626,
        1,
        273,
        286,
        -47,
        30,
        -2,
        -8,
        153,
        6,
        92,
        -12,
        0,
        4,
        -4,
        0,
        59,
        5,
        34,
        -14,
        9,
        41,
        1,
        29,
        17,
        -10,
        -7,
        8,
        1,
        -6,
        2,
        22,
        -2,
        0,
        16,
        3,
        9,
        -7,
        14,
        14,
        5,
        10,
        -2,
        -4,
        0,
        8,
        7,
        3,
        3,
        -5,
        1,
        7,
        4,
        2,
        -2,
        -3,
        2,
        -3,
        5,
        0,
        0,
        3,
        3,
        1,
        -3,
        3,
        3,
        -3,
        5,
        2,
        1,
        0,
        0,
        0,
        -2,
        2,
        0,
        1,
        0,
        3,
        2,
        2,
        -3,
        1,
        1,
        -2,
        1,
        -4,
        -2,
        -2,
        1,
        2,
        0,
        -2,
        0,
        0,
        2,
        -2,
        2,
        2,
        -1,
        3,
        1,
        -1,
        -1,
        -1,
        1,
        0,
        -2,
        1,
        0,
        0,
        0,
        -2,
        -1,
        -1,
        0,
        0,
        -1,
        -1,
        2,
        1,
        1,
        -1,
        -1,
        -1,
        -1,
        -1,
        1,
        1,
        -1,
        -1,
        1,
        0,
        -1,
        0,
        -1,
        1,
        0,
        0,
        1,
        0,
        0,
        -2,
        2,
        0,
        2,
        -1,
        0,
        0,
        0,
        -2,
        0,
        -1,
        0,
        0,
        -1,
        -1,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        1,
        1,
        1,
        -1,
        -1,
        1,
        1,
        0,
        0,
        -1,
        -1,
        -1,
        -1,
        0,
        0,
        0,
        1,
        0,
        0,
    ],
    [
        842609326,
        1139374,
        12974,
        55912,
        -221,
        -248,
        8878,
        782,
        -82,
        78,
        2451,
        -49,
        1000,
        923,
        104,
        -53,
        -13,
        8,
        426,
        -15,
        222,
        54,
        26,
        6,
        -2,
        -6,
        130,
        -5,
        99,
        19,
        -1,
        79,
        -1,
        53,
        40,
        -5,
        8,
        -8,
        8,
        15,
        -1,
        35,
        -1,
        0,
        26,
        0,
        26,
        10,
        17,
        12,
        -6,
        14,
        2,
        6,
        2,
        10,
        8,
        1,
        10,
        2,
        -1,
        5,
        5,
        3,
        7,
        3,
        3,
        3,
        3,
        3,
        3,
        -3,
        3,
        5,
        5,
        2,
        2,
        0,
        0,
        -3,
        0,
        0,
        3,
        -1,
        3,
        1,
        0,
        1,
        2,
        0,
        1,
        1,
        -2,
        2,
        2,
        1,
        0,
        -2,
        0,
        4,
        -2,
        -2,
        2,
        2,
        0,
        0,
        0,
        0,
        -1,
        -1,
        0,
        1,
        0,
        -2,
        1,
        2,
        -1,
        1,
        -1,
        -1,
        0,
        0,
        1,
        -1,
        1,
        1,
        -1,
        -1,
        -1,
        1,
        -1,
        1,
        1,
        0,
        2,
        2,
        0,
        0,
        0,
        0,
        0,
        -1,
        -1,
        2,
        0,
        1,
        -2,
        -2,
        1,
        1,
        -1,
        0,
        0,
        -2,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        -1,
        -1,
        0,
        -1,
        -1,
        1,
        2,
        -1,
        -1,
        -1,
        0,
        0,
        1,
        1,
        -1,
        0,
        0,
        -1,
        -1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        -2,
        0,
        1,
        1,
    ],
    [
        18538750076,
        8507516,
        123004,
        249458,
        1598,
        248,
        28796,
        2652,
        380,
        156,
        6326,
        76,
        2354,
        1990,
        370,
        86,
        46,
        -8,
        798,
        14,
        364,
        132,
        0,
        20,
        12,
        0,
        194,
        5,
        166,
        54,
        16,
        104,
        4,
        66,
        50,
        14,
        42,
        8,
        2,
        30,
        6,
        38,
        2,
        0,
        28,
        2,
        38,
        14,
        14,
        8,
        8,
        13,
        -2,
        12,
        0,
        8,
        6,
        5,
        14,
        10,
        1,
        1,
        4,
        6,
        2,
        -4,
        6,
        6,
        0,
        6,
        -1,
        3,
        2,
        6,
        2,
        0,
        0,
        6,
        -2,
        4,
        2,
        0,
        0,
        0,
        2,
        0,
        0,
        1,
        4,
        -2,
        -1,
        -1,
        6,
        -2,
        2,
        2,
        0,
        5,
        4,
        0,
        0,
        2,
        1,
        1,
        0,
        0,
        -2,
        2,
        3,
        0,
        2,
        -2,
        -1,
        2,
        -1,
        0,
        -1,
        0,
        1,
        1,
        -1,
        -1,
        0,
        2,
        0,
        0,
        0,
        2,
        2,
        -1,
        -1,
        -2,
        -2,
        -1,
        0,
        0,
        0,
        0,
        -1,
        -1,
        0,
        1,
        0,
        0,
        0,
        -1,
        1,
        0,
        0,
        0,
        1,
        -1,
        -1,
        2,
        0,
        -1,
        3,
        0,
        0,
        0,
        0,
        0,
        -1,
        0,
        0,
        0,
        -2,
        -1,
        0,
        0,
        1,
        1,
        1,
        0,
        2,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        -1,
        -1,
        -1,
        -1,
        0,
        0,
        1,
        1,
        -1,
        -1,
    ],
    [
        19360062527,
        9362495,
        -58305,
        297482,
        1508,
        -247,
        35903,
        -833,
        63,
        -65,
        8152,
        27,
        2378,
        2652,
        -246,
        -52,
        -12,
        9,
        1072,
        -6,
        511,
        -65,
        -25,
        -1,
        -1,
        7,
        266,
        -4,
        120,
        -40,
        -5,
        155,
        -5,
        91,
        74,
        20,
        -14,
        -7,
        -6,
        -20,
        4,
        60,
        0,
        1,
        39,
        0,
        16,
        -16,
        26,
        7,
        -2,
        18,
        3,
        -9,
        -1,
        15,
        8,
        2,
        2,
        -6,
        0,
        6,
        6,
        8,
        -8,
        3,
        0,
        -5,
        3,
        10,
        3,
        -2,
        3,
        -1,
        -5,
        0,
        0,
        -2,
        -2,
        -2,
        2,
        1,
        -2,
        2,
        -4,
        2,
        1,
        2,
        -1,
        0,
        -1,
        -1,
        0,
        0,
        0,
        -2,
        0,
        2,
        3,
        -1,
        2,
        -1,
        -2,
        -2,
        1,
        1,
        -1,
        -1,
        1,
        -2,
        0,
        -3,
        -1,
        2,
        2,
        -2,
        0,
        -2,
        3,
        0,
        0,
        0,
        0,
        0,
        -1,
        -1,
        0,
        -2,
        -1,
        2,
        -1,
        -1,
        -1,
        1,
        0,
        0,
        0,
        0,
        -1,
        -1,
        0,
        0,
        -1,
        -1,
        0,
        -1,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        -1,
        0,
        0,
        0,
        1,
        -1,
        -1,
        2,
        1,
        0,
        0,
        0,
        1,
        1,
        0,
        0,
        -1,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        1,
        1,
        0,
        0,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        0,
        -1,
        1,
        1,
    ],
]


def characters():
    G = central[0]
    assert (
        len(central) == 194
        and G == 808017424794512875886459904961710757005754368000000000
    )
    assert all(G % c == 0 for c in central)
    sizes = [G // c for c in central]
    assert sum(sizes) == G
    rows = [[1] * len(central)] + character
    assert [r[0] for r in rows] == N
    assert all(
        x * x == sum(r) for x, r in zip(rows[1], zip(*rows, strict=True), strict=True)
    )

    def inv(*ix):
        return Q(
            sum(
                g * prod(c) for g, *c in zip(sizes, *(rows[i] for i in ix), strict=True)
            ),
            G,
        )

    I = range(6)
    assert all(inv(i, j) == int(i == j) for i in I for j in I)
    n = [[inv(1, i, j) for j in I] for i in I]
    assert n == [
        [0, 1, 0, 0, 0, 0],
        [1, 1, 1, 1, 1, 1],
        [0, 1, 1, 1, 0, 1],
        [0, 1, 1, 1, 1, 1],
        [0, 1, 0, 1, 1, 1],
        [0, 1, 1, 1, 1, 2],
    ]
    return n


def slide(n):
    w = setting()
    I = range(6)
    number = lambda q: sp.Rational(int(q.p), int(q.q))
    R = sp.Matrix(6, 6, lambda i, j: number(w["W"][i][j].val(cx) / vc))
    D = sp.diag(*N)
    t = R[:, 1]
    eps = sp.Matrix([1, 1, -1, 1, 1, -1])
    assert t == sp.Matrix([13858, 2697, 845, 155, -7, -1]) / 13858
    assert R * R == sp.eye(6) and D * R == R.T * D
    assert R * eps == eps and sum(n * s for n, s in zip(N, eps)) == d
    T = R.T * D * sp.diag(*t) * R
    assert all(bool(T[i, j]) == bool(n[i][j]) for i in I for j in I)

    def f(i, j, k, tensor):
        if not T[i, j] or not T[j, k]:
            return 0
        if i == 1:
            return t[j] * T[j, k]
        if k == 1:
            return t[j] * T[j, i]
        if j == 1:
            return N[i] * t[i] * t[k] * R[i, k]
        return sp.Symbol(tensor + str(min(i, k)) + str(j) + str(max(i, k)))

    H, K = [[sp.Matrix(6, 6, lambda i, k: f(i, j, k, h)) for j in I] for h in "hk"]
    eq = [
        H[j][i, k] - sum(R[r, i] * K[k][r, j] for r in I)
        for i in I
        for j in I
        for k in I
    ]
    var = sorted(
        set.union(*(z.free_symbols for z in eq)),
        key=lambda x: (str(x).startswith("h"), str(x)),
    )
    assert len(var) == 64
    sol = dict(zip(var, next(iter(sp.linsolve(eq, var)))))
    u, v = sp.symbols("h545 h555")
    assert [z for z in var if sol[z] == z] == [u, v]
    H = [h.subs(sol) for h in H]
    assert H == [k.subs(sol) for k in K]

    def defect(j):
        S = [i for i in I if T[i, j]]
        W = H[j].extract(S, S)
        L = sp.diag(*[T[i, j] for i in S])
        return W * L.inv() * W - L

    candidates = sp.solve([defect(j)[1, 1] for j in (2, 4)], [u, v], dict=True)
    assert len(candidates) == 4 and all(
        t.is_Rational for g in candidates for t in g.values()
    )
    good = [g for g in candidates if defect(3).subs(g).rank() == 0]
    assert good == [
        {u: sp.Rational(1567315669535, 338), v: -sp.Rational(85327367467219, 17672)}
    ]
    for j in I:
        assert H[j].subs(good[0]) * eps == eps[j] * sp.diag(*eps) * T[:, j]
        assert defect(j).subs(good[0]).rank() == int(j == 5)
    print("Verified the five-point system and slide.", flush=True)


if __name__ == "__main__":
    slide(characters())
    marked()
    exceptional(norms())
    print("Monster: rank-one calculation complete.")
