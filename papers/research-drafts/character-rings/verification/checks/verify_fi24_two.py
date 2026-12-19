"""A valuation argument and a five-point calculation for Fi24'.
Python 3.11+, assertions enabled. Requires SymPy (tested with 1.14.0),
python-flint (0.9.0), Singular (4.4.1) and msolve (0.7.5) on PATH.
The large calculation is a single basis over the prime field. Use
only the exact linear algebra options. Allow several minutes for it.
"""

import re
from tempfile import TemporaryDirectory
from pathlib import Path
from itertools import combinations_with_replacement as comb
import sympy as sp
from flint import fmpq as Q, fmpq_mpoly_ctx as ctx
from itertools import combinations, product
from math import prod, lcm
from functools import cache
import subprocess

p = 1000003
N = [1, 8671, 57477, 1666833, 4864431, 32715683, 35873145]
d = N[1]
A = sp.Rational(1, d * (d - 1))
C = sp.Rational(d + 1, 4 * d * (d - 1))
J = sp.Rational(1, 4 * d * (d - 1) ** 2)


def sr(f, T):
    @cache
    def ev(f):
        if isinstance(f, (int, sp.Rational)):
            a, b = map(int, sp.Rational(f).as_numer_denom())
            return T.constant(Q(a, b))
        if f.is_Symbol:
            return T.gen(T.names().index(str(f)))
        if f.is_Add:
            return sum(map(ev, f.args))
        if f.is_Mul:
            return prod(map(ev, f.args))
        if f.is_Pow:
            assert f.args[1] >= 0 and f.args[1].is_integer
            return ev(f.args[0]) ** int(f.args[1])
        raise ValueError(str(f))

    return ev(f)


def sc(f, T):
    r = sr(f, T)
    q = lcm(*(int(c.q) for c in r.coeffs()))
    assert q % p
    return str(T.from_dict({e: int(a) % p for e, a in (q * r).terms()})).replace(
        " ", ""
    )


U = range(7)
assert sp.isprime(p)
for w in range(1, 64):
    assert sum(N[j] for j in range(1, 7) if w & (1 << (j - 1))) % p
gaps = [(1, 2, 2), (1, 2, 4), (1, 2, 6), (1, 4, 4), (2, 2, 3), (2, 2, 5), (2, 3, 4)]


def classical():
    # P is determined by its upper-left five-by-five block on the nonunit indices.
    vals = [
        (2486, 37588785),
        (-11, 1296165),
        (44, 20240115),
        (-64, 37588785),
        (62, 263121495),
        (319, 72585240),
        (-11, 9771090),
        (-1, 3456440),
        (1, 22091160),
        (286, 991765635),
        (1, 13493410),
        (-1, 86240490),
        (31, 254447160),
        (-409, 23154691560),
        (2909, 1134579886440),
    ]
    return [sp.Rational(*t) for t in vals]


def model(data):
    P = sp.zeros(7)
    I = range(1, 6)
    for (i, j), q in zip(comb(I, 2), data, strict=True):
        P[i, j] = P[j, i] = q
    for i in range(1, 7):
        P[6, i] = P[i, 6] = -sum(N[t] * P[i, t] for t in I) / N[6]
    R = sp.Matrix(
        7,
        7,
        lambda i, j: (
            sp.Rational(N[j], d)
            if not i * j
            else int(i == j) - N[j] * (A + 2 * P[i, j])
        ),
    )
    return P, R


def basis():
    I = range(1, 6)
    V = [sp.Symbol("z%d%d" % (i, j)) for i, j in comb(I, 2)]
    P, R = model(V)
    D = sp.diag(*N)
    K = P * D * P - P
    t = R[:, 1]
    q = t.multiply_elementwise(t)
    sq = R * q - q
    fs = [(P * D).trace() - 2] + [K[i, j] for i, j in comb(I, 2)] + [sq[i] for i in I]
    fs += [
        N[i] * N[j] * N[k] * sum(R[i, h] * R[j, h] * R[k, h] / N[h] ** 2 for h in U)
        for i, j, k in gaps
    ]
    for l, h in comb(list(combinations(I, 3)), 2):
        fs.append(P.extract(l, h).det(method="berkowitz"))
    T = ctx.get(tuple(map(str, V)))
    polys = [sc(q, T) for q in fs]
    assert len(polys) == 83 and "0" not in polys
    src = ",".join(T.names()) + "\n" + str(p) + "\n" + ",\n".join(polys) + "\n"
    with TemporaryDirectory() as path:
        where = Path(path) / "input.ms"
        where.write_text(src)
        r = subprocess.run(
            ["msolve", "-f", str(where), "-l", "2", "-g", "2"],
            text=True,
            check=True,
            capture_output=True,
        )
    val = classical()
    got = re.findall(r"1\*(z[1-5][1-5])\^1\+(\d+)", r.stdout)
    expected = [
        (str(x), str((-int(v.p) * pow(int(v.q), -1, p)) % p)) for x, v in zip(V, val)
    ]
    assert sorted(got) == sorted(expected), r.stdout[-1600:]
    print("Reduced basis consists of 15 translated coordinates", flush=True)


def rational():
    P, R = model(classical())
    D = sp.diag(*N)
    t = R[:, 1]
    q = t.multiply_elementwise(t)
    assert (P * D).trace() == 2 and P * D * P == P and R * q == q
    assert all(
        not sum(N[z] * R[z, i] * R[z, j] * R[z, k] for z in U) for i, j, k in gaps
    )
    assert all(int(z.q) % p for z in R)
    return R


# Centralizer orders and rational rows 2, 3, 8, 9, 10, 11 of the ordinary
# character table F3+ from GAP CTblLib 1.3.11. External input.
central = [
    1255205709190661721292800,
    258247006617600,
    160526499840,
    44569618329600,
    2424391326720,
    14285134080,
    153055008,
    38211264,
    39813120,
    5806080,
    294912,
    907200,
    78382080,
    19595520,
    10077696,
    2985984,
    2239488,
    559872,
    69984,
    69984,
    62208,
    23328,
    5184,
    17640,
    2058,
    2304,
    1536,
    768,
    472392,
    262440,
    209952,
    59049,
    13122,
    972,
    2400,
    960,
    132,
    124416,
    31104,
    13824,
    8640,
    5184,
    3888,
    2592,
    1152,
    864,
    864,
    576,
    432,
    144,
    234,
    168,
    42,
    5400,
    405,
    270,
    32,
    17,
    2592,
    1296,
    648,
    648,
    162,
    108,
    108,
    108,
    120,
    80,
    252,
    63,
    42,
    42,
    44,
    23,
    23,
    288,
    288,
    72,
    72,
    48,
    48,
    48,
    26,
    81,
    81,
    81,
    28,
    29,
    29,
    120,
    30,
    33,
    33,
    35,
    432,
    432,
    108,
    36,
    117,
    117,
    117,
    117,
    84,
    42,
    42,
    45,
    45,
    60,
]
character = [
    [
        8671,
        351,
        -33,
        247,
        -77,
        85,
        4,
        13,
        31,
        -1,
        -1,
        21,
        -9,
        -15,
        27,
        -9,
        3,
        9,
        0,
        12,
        -3,
        0,
        -3,
        5,
        -2,
        -1,
        7,
        -1,
        4,
        -5,
        13,
        4,
        -5,
        4,
        1,
        -3,
        3,
        7,
        -5,
        7,
        -1,
        1,
        -2,
        -1,
        -1,
        1,
        1,
        5,
        -1,
        2,
        0,
        1,
        2,
        -3,
        3,
        0,
        -1,
        1,
        -3,
        -3,
        0,
        3,
        3,
        0,
        0,
        0,
        -1,
        1,
        2,
        -1,
        1,
        1,
        -1,
        0,
        0,
        -1,
        -1,
        -1,
        -1,
        1,
        -1,
        -1,
        0,
        1,
        1,
        1,
        -1,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        1,
        1,
        -2,
        -1,
        0,
        0,
        0,
        0,
        -2,
        -1,
        -1,
        0,
        0,
        -1,
    ],
    [
        57477,
        1157,
        133,
        534,
        615,
        210,
        48,
        -15,
        69,
        21,
        5,
        27,
        86,
        70,
        23,
        22,
        7,
        14,
        -4,
        16,
        10,
        4,
        1,
        14,
        0,
        5,
        5,
        -3,
        -6,
        30,
        12,
        -6,
        3,
        3,
        7,
        3,
        2,
        6,
        15,
        6,
        6,
        6,
        6,
        3,
        -1,
        -3,
        -3,
        2,
        0,
        2,
        4,
        2,
        0,
        9,
        0,
        0,
        1,
        0,
        4,
        8,
        -2,
        2,
        1,
        -1,
        1,
        1,
        1,
        -1,
        2,
        -1,
        0,
        0,
        2,
        0,
        0,
        2,
        2,
        -1,
        -1,
        -1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        -1,
        -1,
        1,
        0,
        -1,
        -1,
        -1,
        0,
        0,
        0,
        0,
        1,
        1,
        -2,
        -2,
        2,
        0,
        0,
        0,
        0,
        1,
    ],
    [
        1666833,
        11153,
        273,
        3093,
        -1848,
        987,
        -66,
        51,
        209,
        49,
        -15,
        83,
        -43,
        -105,
        56,
        21,
        -24,
        47,
        2,
        30,
        3,
        -6,
        3,
        14,
        0,
        1,
        9,
        1,
        -12,
        -21,
        24,
        -12,
        6,
        6,
        3,
        3,
        3,
        5,
        -16,
        5,
        -11,
        -1,
        -4,
        4,
        0,
        -1,
        -1,
        3,
        1,
        0,
        -1,
        2,
        0,
        -7,
        2,
        2,
        1,
        0,
        0,
        -4,
        0,
        -1,
        0,
        2,
        0,
        0,
        -1,
        -1,
        -1,
        2,
        0,
        0,
        -1,
        0,
        0,
        1,
        1,
        1,
        1,
        0,
        1,
        1,
        -1,
        0,
        0,
        0,
        0,
        0,
        0,
        -3,
        0,
        0,
        0,
        -1,
        -4,
        -4,
        2,
        1,
        -1,
        -1,
        -1,
        -1,
        -1,
        0,
        0,
        -1,
        -1,
        -1,
    ],
    [
        4864431,
        13871,
        -1105,
        4836,
        4917,
        867,
        -24,
        156,
        175,
        -97,
        15,
        56,
        164,
        155,
        101,
        -28,
        -43,
        11,
        20,
        20,
        -13,
        8,
        -4,
        5,
        5,
        -9,
        7,
        -1,
        3,
        39,
        21,
        3,
        12,
        3,
        -4,
        0,
        0,
        4,
        13,
        4,
        -4,
        -5,
        4,
        -7,
        -3,
        4,
        4,
        3,
        -1,
        0,
        0,
        -3,
        1,
        11,
        2,
        2,
        -1,
        0,
        5,
        5,
        -1,
        -1,
        2,
        -1,
        -1,
        -1,
        -2,
        0,
        -1,
        2,
        -1,
        -1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        -1,
        -1,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        -1,
        0,
        0,
        0,
        0,
        1,
        1,
        1,
        -1,
        0,
        0,
        0,
        0,
        3,
        1,
        1,
        -1,
        -1,
        1,
    ],
    [
        32715683,
        43043,
        -2653,
        25298,
        -1837,
        2618,
        26,
        -91,
        291,
        -77,
        3,
        133,
        -238,
        -70,
        275,
        -46,
        83,
        -22,
        -22,
        38,
        -22,
        -10,
        5,
        0,
        0,
        -5,
        11,
        3,
        -1,
        -19,
        44,
        -1,
        8,
        -1,
        -7,
        -3,
        0,
        18,
        3,
        18,
        10,
        6,
        0,
        -5,
        3,
        -3,
        -3,
        6,
        -2,
        0,
        0,
        0,
        0,
        -2,
        -2,
        -2,
        -1,
        -1,
        -4,
        -4,
        -1,
        5,
        2,
        -1,
        -1,
        -1,
        3,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        -2,
        -2,
        1,
        1,
        -1,
        0,
        0,
        0,
        -1,
        -1,
        -1,
        0,
        0,
        0,
        2,
        0,
        0,
        0,
        0,
        0,
        0,
        3,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        1,
        0,
    ],
    [
        35873145,
        53625,
        4473,
        27000,
        4158,
        2457,
        27,
        54,
        185,
        105,
        -7,
        120,
        120,
        189,
        246,
        120,
        -18,
        21,
        3,
        27,
        33,
        3,
        6,
        -14,
        0,
        9,
        9,
        1,
        27,
        0,
        54,
        27,
        0,
        0,
        0,
        8,
        0,
        8,
        14,
        8,
        0,
        -7,
        -1,
        6,
        2,
        2,
        2,
        5,
        3,
        -1,
        -4,
        -2,
        0,
        0,
        3,
        -3,
        1,
        0,
        6,
        6,
        3,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        -2,
        0,
        0,
        0,
        -1,
        -1,
        0,
        0,
        0,
        0,
        0,
        1,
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
        0,
        0,
        1,
        2,
        2,
        -1,
        0,
        -1,
        -1,
        2,
        2,
        1,
        0,
        0,
        0,
        0,
        0,
    ],
]


def characters():
    G = central[0]
    assert len(central) == 108 and G == 1255205709190661721292800
    assert all(G % c == 0 for c in central)
    sizes = [G // c for c in central]
    assert sum(sizes) == G
    rows = [[1] * len(central)] + character
    assert [r[0] for r in rows] == N
    assert all(
        x * x == sum(r) for x, r in zip(rows[1], zip(*rows, strict=True), strict=True)
    )

    def inv(*ix):
        return sp.Rational(
            sum(
                g * prod(c) for g, *c in zip(sizes, *(rows[i] for i in ix), strict=True)
            ),
            G,
        )

    I = range(7)
    assert all(inv(i, j) == int(i == j) for i in I for j in I)
    n = [[inv(1, i, j) for j in I] for i in I]

    assert n == [
        [0, 1, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 1, 1, 1],
        [0, 1, 0, 1, 0, 1, 0],
        [0, 1, 1, 1, 1, 1, 1],
        [0, 1, 0, 1, 0, 1, 1],
        [0, 1, 1, 1, 1, 2, 2],
        [0, 1, 0, 1, 1, 2, 1],
    ]
    assert [r for r in comb(range(1, 7), 3) if not inv(*r)] == gaps
    return n


def slide(n):
    R = rational()
    I = range(7)
    D = sp.diag(*N)
    t = R[:, 1]
    eps = sp.Matrix([1, -1, 1, 1, -1, -1, 1])
    assert t == sp.Matrix([714, -105, 105, -27, 21, -3, 1]) / 714
    assert R * R == sp.eye(7) and D * R == R.T * D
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

    H, K = [[sp.Matrix(7, 7, lambda i, k: f(i, j, k, h)) for j in I] for h in "hk"]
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
    assert len(var) == 98
    sol = dict(zip(var, next(iter(sp.linsolve(eq, var)))))

    assert all(z.is_Rational for z in sol.values())
    H = [h.subs(sol) for h in H]
    assert H == [k.subs(sol) for k in K]

    def defect(j):
        S = [i for i in I if T[i, j]]
        W = H[j].extract(S, S)
        L = sp.diag(*[T[i, j] for i in S])
        return W * L.inv() * W - L

    for j in I:
        assert H[j] * eps == eps[j] * sp.diag(*eps) * T[:, j]
        assert (
            defect(j).rank()
            == sum(max(0, q - 1) for q in n[j])
            == [0, 0, 0, 0, 0, 2, 1][j]
        )
    print(
        "Checked input character products, rational matrix and five-point slide",
        flush=True,
    )


# All the remaining tests are small exact checks over the residue field.
def empty(eq, unit=()):
    eq = list(eq)
    if unit:
        eq.append(sp.Symbol("zz") * prod(unit) - 1)
    V = sorted(set().union(*(sp.sympify(x).free_symbols for x in eq)), key=str)
    T = ctx.get(tuple(map(str, V)))
    src = "ring R=" + str(p) + ",(" + ",".join(T.names()) + "),dp;\noption(redSB);\n"
    src += "ideal I=" + ",\n".join(sc(f, T) for f in eq) + ";\n"
    src += "ideal J=std(I);vdim(J);quit;"
    ret = subprocess.run(
        ["Singular", "-q"], input=src, text=True, capture_output=True, check=True
    )
    assert not ret.stderr and ret.stdout.strip() == "0", (src, ret.stdout, ret.stderr)


def mod(t):
    q = sp.Rational(t)
    return int(q.p) * pow(int(q.q), -1, p) % p


def sym(s):
    return sp.symbols(s)


def vector(one, two, three, four, five):
    v = [0, one, two, three, four, five]
    v.append(-sum(n * x for n, x in zip(N, v)) / sp.Integer(N[6]))
    return list(map(sp.sympify, v))


def S(*a):
    return sum(n * prod(y) for n, *y in zip(N, *a))


def M(f, s):
    return [
        J * s * s
        + f[i] * f[j] * (f[i] + f[j] - 1 + 2 * C * s)
        - int(i == j) * s * (A * s + 2 * f[i]) / (4 * sp.Integer(N[i]))
        for i, j in ((2, 2), (2, 4), (2, 6), (4, 4))
    ]


x, y, z, w = sym("x y z w")
i, j, l, m = sym("i j l m")
s, h, c = sym("s h c")


def base(f, g, iso=True):
    return [S(f, f), S(f, f, f), S(f, g), S(f, f, g)] + ([S(g, g)] if iso else [])


def fast():
    half = sp.Rational(1, 2)
    for t, u in product([0, half], repeat=2):
        f = vector(1, half, y, t, w)
        empty([S(f, f), S(f, f, f), f[6] - u])
    for t in (0, half):
        f = vector(1, 0, y, t, w)
        for q in (y, w, f[6], f[6] - 1, y - w):
            empty([S(f, f), S(f, f, f), q])
    f = vector(1, 0, y, half, w)
    for g in [vector(0, 0, 1, 0, m), vector(0, 0, j, 0, 1)]:
        empty(base(f, g, False))
    for q in (0, 1):
        f = vector(1, x, y, q * x, w)
        g = vector(0, 1, j, q, m)
        H = x * x * (2 * x - 1)
        empty(base(f, g) + [x * f[6] * (x + f[6] - 1) - H * g[6]], [H])
    f = vector(1, 0, y, z, w)
    g = vector(0, 0, j, 1, m)
    det = z * (z - 1) * g[6] - f[6] * (f[6] - 1)
    H = z * z * (2 * z - 1)
    ef = y * z * (y + z - 2) - H * j
    eg = -H * (y + z * j)
    for q in [z * (z - 1) * eg + H * ef, S(f, g, g)]:
        empty(base(f, g) + [det, q])
    for t in (0, half):
        f = vector(1, 0, y, t, w)
        g = vector(0, i, j, l, m)
        for k in (2, 3, 4, 5):
            # Cover projective g by these four charts. The last component
            # follows from centering.
            eq = base(f, g) + [g[k] - 1]
            for a in ([i, S(f, g, g)] if t else [i, l, j, S(g, g, g)]):
                empty(eq + [a])
            if t:
                L = 2 * S(f, g, g)
                b = S(g, g)
                u = f[6]
                de = t * (t - 1) * g[6] * (u * b - L) - u * (u - 1) * l * (t * b - L)
                for a in (b, L, de):
                    empty(base(f, g, False) + [g[k] - 1, i, a])
        if t:
            g = vector(0, 1, j, l, m)
            L = 2 * S(f, g, g)
            b = S(g, g)
            u = f[6]
            de = t * (t - 1) * g[6] * (u * b - L) - u * (u - 1) * l * (t * b - L)
            for k in (3, 4, 5, 6):
                empty(
                    base(f, g, False) + [L, de],
                    [g[k] - sp.Rational(N[2], d * d - 1 - N[2]) * (f[k] - 1)],
                )
    checks(1)
    checks(2)
    print("Residue checks with maximal first diagonal passed", flush=True)


def checks(n):
    R = d * d - 1 - N[2] - (N[4] if n == 2 else 0)
    a = sp.Rational(N[2], R) if n == 1 else c
    idx = [2] if n == 1 else [2, 4]
    g = {2: 1, 4: (a * R - N[2]) / sp.Integer(N[4])}
    f = {2: -a, 4: z}
    b = sum(N[t] * g[t] ** 2 for t in idx) + a * a * R
    L = 2 * (a * a * b + sum(N[t] * f[t] * (g[t] + a) ** 2 for t in idx))
    D = L / b if n == 1 else h
    eq = [
        J * b * b
        - f[i] * f[j]
        + g[i] * g[j] * (f[i] + f[j] - D)
        - int(i == j) * b * (A * b + 2 * f[i]) / (4 * N[i])
        for i, j in comb(idx, 2)
    ]
    if n == 1:
        assert eq == [sp.Rational(41184082275, 28210804839997)] and mod(eq[0])
    else:
        empty([b * h - L] + eq, [b])


def slow():
    def fcond(f):
        return [S(f), S(f, f) - s, S(f, f, f) - s * (1 - C * s)]

    f = [0, 1] + [sp.Rational(-d, d * d - 1 - d)] * 5
    empty(fcond(f))
    for pos in range(2, 7):
        common = (-d - N[pos] * y) / sp.Integer(d * d - d - 1 - N[pos])
        f = [0, 1] + [y if q == pos else common for q in range(2, 7)]
        E = M(f, s)
        for t in [s, common - y] + E:
            empty(fcond(f) + [t])
        if pos in (3, 5, 6):
            g = vector(0, 1, j, l, m)
            empty(
                fcond(f)
                + [g[pos], S(g, g), S(g, g, g), E[0] * l * l - 2 * E[1] * l + E[3]]
            )
    for support in [(2, 4, 6), *combinations((3, 4, 5, 6), 3)]:
        T = iter([y, z])
        f = [0, 1] + [x if q in support else next(T) for q in range(2, 7)]
        empty(fcond(f) + M(f, s)[:2])
    print("Residue checks with smaller first diagonal passed", flush=True)


def last():
    J2 = J - A / (4 * N[2])
    J4 = J - A / (4 * N[4])
    assert mod(J2) and mod(J2 * J4 - J * J)
    t = J / J2
    assert mod(N[2] + N[4] * t * t + (N[2] + N[4] * t) ** 2 / (N[3] + N[5] + N[6]))
    u = vector(0, 0, y, 1, w)
    v = vector(0, 0, 1, 0, m)
    empty(
        [
            S(u, u),
            S(u, u, u),
            S(u, v),
            2 * S(u, u, v) * v[6] + u[6] * (1 - u[6]) * S(v, v),
        ]
    )
    print("Last plane checks passed", flush=True)


if __name__ == "__main__":
    slide(characters())
    fast()
    slow()
    last()
    basis()
    print("Rank two and slide checks complete.")
