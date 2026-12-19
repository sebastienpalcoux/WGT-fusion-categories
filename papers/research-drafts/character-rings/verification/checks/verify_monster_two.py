"""Checks for the rank-two projection in the Monster recognition argument.
Python 3.11+, assertions enabled. Requires python-flint (tested with 0.9.0),
SymPy (1.14.0) and the executable Singular (4.4.1) on PATH.
The full calculation can take several minutes.
"""

import re, subprocess
from functools import cache
from itertools import product, combinations, combinations_with_replacement as comb
from math import lcm, prod
import sympy as sp
from flint import (
    fmpq as Q,
    fmpq_poly as F,
    fmpq_mpoly_ctx as ctx,
    nmod_mat as mat,
    nmod_poly as nmp,
    fq_default_ctx,
    fmpz_mod_poly_ctx,
)

N = [1, 196883, 21296876, 842609326, 18538750076, 19360062527]
d = N[1]
p = 1000003
assert sp.isprime(p)
assert all(n % p for n in N)


def run(src):
    r = subprocess.run(
        ["Singular", "-q"],
        input=src,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=True,
    )
    assert (
        "?" not in r.stdout and "error" not in r.stdout and "//" not in r.stdout
    ), r.stdout[:500]
    return r.stdout.strip()


def modtext(f, prime=p):
    m = lcm(*(int(c.denominator) for c in f.coeffs()))
    assert not prime or m % prime
    f = f * m
    if prime:
        f = f.context().from_dict({v: int(t) % prime for v, t in f.terms()})
    return str(f).replace(" ", "")


def finite_ideals(ring, fs):
    src = "ring RR=" + str(p) + ",(" + ",".join(map(str, ring.gens())) + "),dp;\n"
    src += "ideal I=" + ",\n".join(map(modtext, fs)) + ";\nvdim(std(I));quit;\n"
    return int(run(src))


# Homogenized equations on the moment surface. Variables u, v, w
# stand for the fourth, fifth and sixth weighted power sums.


def base():
    A = ctx.get(("a", "x", "z", "u", "v", "w", "s"))
    a, x, z, u, v, w, s = A.gens()
    l = d + 1
    b = a * a
    f = u / (2 * d)
    J = range(3)
    adj = [
        [(1 + a) * f - b * b, b - f, b - 1 - a],
        [b - f, l * f - 1, 1 - l * b],
        [b - 1 - a, 1 - l * b, l * (1 + a) - 1],
    ]
    g = d * (l * adj[0][0] + adj[1][0] + adj[2][0])
    U = lambda y: [1, y, y * y]

    def mul(M, y):
        return [sum(p * q for p, q in zip(r, y)) for r in M]

    def dot(y, q):
        return sum(p * r for p, r in zip(y, q))

    W = lambda y: mul(adj, U(y))
    L = lambda y, z: dot(W(y), U(z))
    G = [
        [2 * d + d * d, 2 * d + d * a, d * b + d],
        [2 * d + d * a, d * b + d * a * (2 * a + 1), u + d * a**3],
        [d * b + d, u + d * a**3, v],
    ]
    G2 = [
        [d + 2 * d + d**2, d * b + d + d * b, u + d],
        [d * b + d + d * b, u + d * b * (1 + 2 * a), v + d * a**4],
        [u + d, v + d * a**4, w],
    ]
    X = W(x)
    Z = W(z)
    B = dot(X, mul(G, Z)) - g * L(x, z) * (x + z)
    E = (1 - x - z) * L(x, z) + x * z * g / d
    M = dot(X, mul(G, X)) - g * L(x, x) * 2 * x + x * g**2 / N[2]
    op = dot(X, [d * b + d, u + d * a**3, v]) - x**3 * g
    F = (
        dot(mul(G, X), mul(adj, mul(G, Z)))
        - g * (dot(X, mul(G, Z)) * (x + z) + dot(X, mul(G2, Z)))
        + g**2 * L(x, z) * (x * x + x * z + z * z)
    )
    ZI = (
        -L(x, z) * ((1 + x) * op - 2 * x * x * a * a * g) * g
        + (op - 2 * x * x * a * g) * z * (L(x, z) + x * g / d) * g
        + 2 * x * (1 + x - a) * F
    )

    def hom(y, k):
        def m(r):
            return (*r[:-1], k - dot(r, (1, 1, 1, 4, 5, 6, 0)))

        return A.from_dict({m(t): c for t, c in y.terms()})

    return A, [hom(b, k) for b, k in zip([B, E, M, ZI], [12, 7, 12, 21])]


def shift(F, i, u):
    A = F[0].context()
    v = list(A.gens())
    v[i] += u
    return [f.compose(*v) for f in F]


def terms(f, i, x=1, y=1):
    k = min(m[i] * x + m[-1] * y for m, c in f.terms())
    return k, f.context().from_dict(
        {m: v for m, v in f.terms() if m[i] * x + m[-1] * y == k}
    )


def boundary():
    A, H = base()
    a, x, z, u, v, w, s = A.gens()
    L = a - x - z
    c = Q(d + 1, 2 * d)
    assert [f.subs({"s": 0}) for f in H] == [
        -d * c * c * a * x * z * u**2 * L,
        c * x * z * u * L,
        -d * c * c * a * x * x * u**2 * (a - 2 * x),
        -d * c**3 * a * x * x * z * u**4 * L,
    ]
    # B, E, M, Z after shifting a, x and z. The shifted variable has
    # weight two because the smooth branch B=0 has that tangent.
    for i, t, orders in [
        (0, -d, [2, 0, 2, 2]),
        (1, 1, [2, 2, 2, 4]),
        (2, 1, [2, 2, 0, 2]),
    ]:
        J = shift(H, i, t * s / (d + 1))
        assert [terms(h, i, 2, 1)[0] for h in J] == orders
    assert [terms(h, 3, 1, 2)[0] for h in H] == [2, 1, 2, 4]
    assert terms(H[0], 3, 1, 3)[0] == 2
    assert (
        H[0].derivative("s").subs({"u": 0, "s": 0})
        == (d + 1) ** 2 * v * x * z * (a - z) * (a - x) * a * a
    )
    # At a-x-z=0 the linear forms of B and Z are proportional.
    J = shift(H, 0, x + z)
    b = terms(J[0], 0)[1]
    z0 = terms(J[3], 0)[1]
    assert z0 == c * x * u * u * b

    T = ctx.get(("a", "x", "b", "z"))
    a, x, b, z = T.gens()
    t = [a, x, b, z]
    t.append(-sum(n * q for n, q in zip(N[1:], t)) / N[5])

    def mom(k):
        return sum(n * q**k for n, q in zip(N[1:], t))

    u, v = mom(4), mom(5)
    fs = [mom(2), mom(3)]
    lines = [a, x, z, u, a - x - z]
    for i, h in enumerate(lines):
        m = 24 if i == 3 else 6
        chart = x if i == 0 else a
        eq = fs + [h, chart - 1]
        assert finite_ideals(T, eq) == m
        # The displayed m simple points exhaust the projective
        # intersection, as verified also by the chart test.
        assert (
            run(
                "ring RR="
                + str(p)
                + ",(a,x,b,z),dp;ideal I="
                + ",".join(map(modtext, fs + [h, chart]))
                + ";dim(std(I));quit;"
            )
            == "0"
        )
        # Simplicity by the weighted Vandermonde Jacobian or this determinant.
        from itertools import permutations

        J = [[r.derivative(k) for k in range(4)] for r in eq]
        det = sum(
            (-1) ** sum(j > k for q, j in enumerate(P) for k in P[q + 1 :])
            * prod(J[q][j] for q, j in enumerate(P))
            for P in permutations(range(4))
        )
        for h1 in (
            [det]
            + [r for j, r in enumerate(lines) if i != j]
            + ([v, a - x, a - z] if i == 3 else [])
        ):
            assert finite_ideals(T, eq + [h1]) == 0
    # Affine dimensions, including the locus of zero Gram determinant.
    t = [T.constant(1), a, x, b, z, t[-1] - Q(1, N[5])]

    def mom(k):
        return sum(n * q**k for n, q in zip(N, t))

    fs = [mom(2) - d, mom(3) - d * a * a]
    vals = (a, x, z, mom(4), mom(5), mom(6), T.constant(1))
    B, E, M, Z = [r.compose(*vals) for r in H]
    for h, m in zip([a, E, M, Z], [66, 450, 792, 1356]):
        assert finite_ideals(T, fs + [B, h]) == m
    print("Verified the affine dimensions and boundary calculations.", flush=True)


# Exact lower bounds for the local intersection lengths at the finite
# base points. The quartic separates the four points for a partition.


def points(part):
    a = F([0, 1])
    if len(set(part)) == 1:
        return a - Q(d - 2, d - 1), [F([-Q(1, d - 1)])] * 4
    h = d + (d + 1) * a
    W, V = [sum(n for n, q in zip(N[2:], part) if q == ch) for ch in "01"]
    b = (d + 1) * a**2 - 1
    c = 1 + a - a**2
    u = ((-1 - d * a) * h - V * b) / (W - V)
    v = b - u
    l = u * v + c * h
    g, t, r = h.xgcd(l)
    assert g == 1
    return l / l.leading_coefficient(), [(v if q == "1" else u) * t % l for q in part]


def jets(part, degree):
    f, T = points(part)
    bottom = part == "0000"
    A = ctx.get(("r", "i", "j", "k") if bottom else ("r", "i", "j"))
    g = A.gens()

    def lift(y):
        return sum(t * g[0] ** i for i, t in enumerate(y))

    mod = lift(f)

    def trunc(t, n):
        if not isinstance(t, type(g[0])):
            return A.constant(t)
        t = t % mod
        return A.from_dict({m: k for m, k in t.terms() if sum(m[1:]) <= n})

    def nm(t):
        return trunc(t, degree)

    al = lift(F([0, 1])) % mod
    h = [*map(lift, T)]
    dr = [None] * 4
    b = []
    for s in sorted(set(part)):
        block = [q for q, c in enumerate(part) if c == s]
        u = block.pop()
        for q in block:
            dr[q] = g[1 + len(b)]
            b.append(q)
        dr[u] = (
            -sum(N[q + 2] * dr[q] for q in block) / Q(N[2 + u])
            if block
            else A.constant(0)
        )

    def inv(x):
        f1 = F([x.to_dict().get((i,) + tuple(0 for _ in g[1:]), 0) for i in range(4)])
        s, q, z = f1.xgcd(f)
        assert s == 1
        return lift(q)

    U, V = [sum(n for n, q in zip(N[2:], part) if q == ch) for ch in "01"]
    e = h[0]
    if bottom:
        V = U
        v = e
        dd = inv(2 * d * (al - v))
    else:
        v = h[part.index("1")]
        p1 = 2 * d * (al - v)
        p2 = 2 * U * (e - v)
        p3 = d * (3 * (al**2 - v**2) - 2 * al)
        p4 = 3 * U * (e**2 - v**2)
        dd = inv(nm(p1 * p4 - p2 * p3))
    a = al
    for k in range(1, degree + 1):
        v = -(1 + d * a + (U * e if not bottom else 0)) / V
        t = [a] + [(e if not bottom and q == "0" else v) + r for q, r in zip(part, dr)]
        f1 = trunc(1 - d + sum(n * x**2 for n, x in zip(N[1:], t)), k)
        f2 = trunc(
            1 - d * a**2 + sum(n * trunc(x**2, k) * x for n, x in zip(N[1:], t)), k
        )
        if bottom:
            a = trunc(a - dd * f1, k)
        else:
            a = trunc(a - dd * (p4 * f1 - p2 * f2), k)
            e = trunc(e + dd * (p3 * f1 - p1 * f2), k)
    v = -(1 + d * a + (U * e if not bottom else 0)) / V
    t = [A.constant(1), a] + [
        (e if not bottom and q == "0" else v) + r for q, r in zip(part, dr)
    ]
    assert not sum(n * x for n, x in zip(N, t))

    def mul(*xs):
        z = 1
        for x in xs:
            z = nm(z * x)
        return z

    def mom(k):
        return sum(n * mul(*([x] * k)) for n, x in zip(N, t))

    assert mom(2) == d
    f2 = mom(3) - d * nm(a**2)
    assert bottom or not f2
    x, z = t[2], t[4]
    u, v, w = (mom(i) for i in range(4, 7))
    l = d + 1
    b = nm(a * a)
    qq = u / (2 * d)
    adj = [
        [nm((1 + a) * qq - b * b), b - qq, b - 1 - a],
        [b - qq, l * qq - 1, 1 - l * b],
        [b - 1 - a, 1 - l * b, l * (1 + a) - 1],
    ]
    gg = d * (l * adj[0][0] + adj[1][0] + adj[2][0])

    def dot(x, y):
        return nm(sum(j * k for j, k in zip(x, y)))

    def op(M, x):
        return [dot(r, x) for r in M]

    col = lambda t: [1, t, nm(t * t)]
    X = op(adj, col(x))
    Z = op(adj, col(z))
    G = [
        [2 * d + d * d, 2 * d + d * a, d * b + d],
        [2 * d + d * a, nm(d * b + d * a * (2 * a + 1)), nm(u + d * a**3)],
        [d * b + d, nm(u + d * a**3), v],
    ]
    G2 = [
        [3 * d + d * d, 2 * d * b + d, u + d],
        [2 * d * b + d, nm(u + d * b * (1 + 2 * a)), nm(v + d * b * b)],
        [u + d, nm(v + d * b * b), w],
    ]
    GX = op(G, X)
    GZ = op(G, Z)
    lx = dot(X, col(x))
    lz = dot(X, col(z))
    bz = dot(X, GZ)
    B = bz - mul(gg, lz, x + z)
    E = mul(1 - x - z, lz) + mul(x, z, gg) / d
    M = dot(X, GX) - 2 * mul(gg, lx, x) + mul(x, gg, gg) / N[2]
    W = dot(X, [d * b + d, nm(u + d * a**3), v]) - mul(x, x, x, gg)
    F0 = (
        dot(GX, op(adj, GZ))
        - mul(gg, mul(bz, x + z) + dot(X, op(G2, Z)))
        + mul(gg, gg, lz, nm(x * x + x * z + z * z))
    )
    P = (
        -mul(lz, mul(1 + x, W) - 2 * mul(x, x, b, gg), gg)
        + mul(W - 2 * mul(x, x, a, gg), z, lz + mul(x, gg) / d, gg)
        + 2 * mul(x, 1 + x - a, F0)
    )
    return f, [f2, B, E, M, P]


def strp(p):
    return str(p).replace(" ", "")


def script(part, k=12, prime=0):
    f, H = jets(part, k)
    if part == "0000":
        u = f"ring R={prime},(i,j,k),ds;\n"
    else:
        u = (
            f"ring R=({prime},r),(i,j),ds;\nminpoly="
            + strp(f).replace("x", "r")
            + ";\n"
        )
    for n, h in zip("ABEMZ", H):
        if part == "0000":
            assert not h or h.degrees()[0] == 0
        u += "poly " + n + "=" + strp(h) + ";\n"
    for n in "EMZ":
        u += f"ideal I{n}=std(ideal(A,B,{n})+maxideal({k+1})); vdim(I{n});\n"
    return u + "quit;\n"


def finite_points():
    total = [0, 0, 0]
    for part in ["0000", "0001", "0010", "0011", "0100", "0101", "0110", "0111"]:
        h, t = points(part)
        a = F([0, 1])
        assert len(h.factor()[1]) == 1 and h.factor()[1][0][1] == 1
        assert all(int(c.q) % p for w in [h] + t for c in w)
        red = lambda w: nmp([int(c.p) * pow(int(c.q), -1, p) % p for c in w], p)
        g = red(h)
        assert g.gcd(g.derivative()).degree() == 0
        assert g.gcd(red(a)).degree() == 0
        if part != "0000":
            assert g.gcd(red(t[0] - t[part.index("1")])).degree() == 0
        assert (1 + d * a + sum(n * x for n, x in zip(N[2:], t))) % h == 0
        v = [F([1]), a] + t

        def mom(k):
            return sum(n * x**k for n, x in zip(N, v)) % h

        assert (mom(2) - d) % h == 0 and (mom(3) - d * a * a) % h == 0
        l = d + 1
        assert (
            ((1 + a) * l - 1) * mom(4) - 2 * d * (l * a**4 + 1 + a - 2 * a * a)
        ) % h == 0
        if part == "0000":
            k, target = 18, [24, 64, 108]
        elif part == "0010":
            k, target = 14, [14, 20, 40]
        elif part == "0111":
            k, target = 14, [14, 28, 40]
        elif part.count("1") == 2:
            k, target = 11, [8, 16, 24]
        else:
            k, target = 11, [8, 20, 28]
        vals = list(map(int, run(script(part, k)).splitlines()))
        assert vals == target, (part, vals)
        total = [i + h.degree() * j for i, j in zip(total, vals)]
        print("Local dimensions", part, vals, flush=True)
    assert total == [296, 608, 940]


# Projection equations in ten coordinates. All uses of the Q basis below
# are separate from the finite-field dimension tests.
def projection(r=2):
    I = range(1, 5)
    J = range(6)
    P = sp.zeros(6)
    D = sp.diag(*N)
    for i, j in comb(I, 2):
        P[i, j] = P[j, i] = sp.Symbol(f"z{i}{j}")
    V = sorted(P.free_symbols, key=str)
    for i in range(1, 6):
        P[i, 5] = P[5, i] = -sum(N[j] * P[i, j] for j in I) / N[5]

    def constant(e):
        return sp.Matrix(
            6,
            6,
            lambda i, j: (
                sp.Rational(N[j], d)
                if i * j == 0
                else e * (int(i == j) - sp.Rational(N[j], d * (d - e)))
            ),
        )

    R = constant(1) - 2 * P * D
    L = (R - constant(-1)) * D.inv() / 2
    t = R[:, 1]
    a = t[1]
    q = t.applyfunc(lambda w: w * w)
    U = P * D * P - P
    eq = (
        [(P * D).trace() - r]
        + [U[i, j] for i, j in comb(I, 2)]
        + [(R * q - q)[i] for i in I]
    )

    def M(i, j):
        return sum(N[k] * R[k, i] * R[k, j] * t[k] for k in J)

    for s in (1, -1):
        C = constant(s)
        assert sum(N[k] * C[k, 2] * C[k, 4] * C[k, 1] for k in J)
    eq += [M(2, 4)]
    for n, W in [(r, P), (4 - r, L)]:
        if n <= 2:
            eq += [
                W.extract(i, j).det() for i, j in comb(list(combinations(I, n + 1)), 2)
            ]
    beta = R[2, 4] / N[4]
    E = (1 - t[2] - t[4]) * beta + t[2] * t[4] / d
    u = [sum(R[i, j] * t[j] ** 3 for j in J) for i in J]
    h = sum(R[2, j] * t[j] * R[j, k] * t[k] * R[k, 4] for j in J for k in J) / N[4]

    def Z(i, j):
        z = t[i]
        s = u[i]
        return (
            -beta * ((1 + z) * s - 2 * z * z * a * a)
            + (s - 2 * z * z * a) * t[j] * (beta + z / d)
            + 2 * z * (1 + z - a) * h
        )

    gram = ((1 + d) * (1 + a) - 1) * sum(n * w**4 for n, w in zip(N, t)) / (2 * d) - (
        (1 + d) * a**4 + (1 + a) - 2 * a**2
    )
    checks = {
        "a": a,
        "e": E,
        "m": M(2, 2),
        "n": M(4, 4),
        "z": Z(2, 4),
        "w": Z(4, 2),
        "g": gram,
    }
    C = ctx.get(tuple(map(str, V)))
    assigned = dict(zip(V, C.gens()))

    @cache
    def convert(x):
        if x in assigned:
            return assigned[x]
        if x.is_Rational:
            return C.constant(Q(int(x.p), int(x.q)))
        if x.is_Add:
            return sum(map(convert, x.args))
        if x.is_Mul:
            return prod(map(convert, x.args))
        assert x.is_Pow and x.args[1].is_Integer and x.args[1] >= 0
        return convert(x.args[0]) ** int(x.args[1])

    def start(prime, extra=(), more=""):
        word = lambda f: modtext(convert(f), prime)
        src = f"ring RR={prime},(" + ",".join(map(str, V)) + "),dp;\n"
        src += (
            "ideal II="
            + ",\n".join(map(word, eq + list(extra) + [checks[c] for c in more]))
            + ";\n"
        )
        src += "option(redSB);ideal GG=std(II);\n"
        return src

    return start, checks, convert, t


def low_cases():
    start, _, _, _ = projection(3)
    assert run(start(0) + "vdim(GG);quit;") == "0"
    start, C, conv, t = projection()
    for h in ["0001", "0010", "0011", "0100", "0101", "0110", "0111"]:
        ext = [t[i + 2] - t[h.index(c) + 2] for i, c in enumerate(h) if h.index(c) != i]
        src = start(0, ext) + "vdim(GG);\n"
        if h.count("1") == 2:
            for c in "aemz":
                src += "vdim(std(GG," + modtext(conv(C[c]), 0) + "));\n"
            target = [16, 0, 0, 0, 0]
        else:
            target = [0]
        assert list(map(int, run(src + "quit;").split())) == target
    print("Verified rank three and degenerate rank two over Q.", flush=True)


# The chosen linear form generates each finite quotient used here.
# Recover its equation and each coordinate by linear algebra on powers.
def parse(L):
    data = L.splitlines()
    n = int(data[2])
    nm = len(data) - n - 4
    mon = {}
    for i, f in enumerate(data[3:]):
        for v in re.findall("[+-]?[^+-]+", f):
            m = re.match("^([+-]?)([0-9]*)[*]?(.*)$", v)
            e, c, t = m.groups()
            a = int(c or "1") * (-1 if e == "-" else 1)
            mon.setdefault(t, [0] * (n + 1 + nm))[i] = a % p
    assert len(mon) == n
    T = mat(list(mon.values()), p).transpose()
    V = T.tolist()
    B = mat(V[nm:-1], p)
    assert B.rank() == n
    C = mat(V[:nm] + [V[-1]], p) * B.inv()
    M = [nmp(list(map(int, u)), p) for u in C.tolist()]
    pol = nmp([0] * n + [1], p) - M[-1]
    return pol, M[:-1]


def residues(output):
    f, Z = parse(output)
    assert len(Z) == 10
    for g, e in f.factor()[1]:
        B = fq_default_ctx(
            modulus=fmpz_mod_poly_ctx(p)(list(map(int, g))), fq_type="FQ_NMOD"
        )

        def val(x):
            return B([int(t) for t in x % g])

        yield B, list(map(val, Z)), g, e


def data(B, Z, N=N):
    d = N[1]
    m = len(N) - 1
    I = list(range(m + 1))
    P = [[B(0) for i in I] for j in I]
    for (i, j), w in zip(comb(range(1, m), 2), Z):
        P[i][j] = P[j][i] = w
    for j in range(1, m + 1):
        P[m][j] = P[j][m] = -sum(N[i] * P[i][j] for i in range(1, m)) / N[m]

    def mat(f):
        return [[f(i, j) for j in I] for i in I]

    R = mat(
        lambda i, j: (
            B(N[j]) / d
            if not i * j
            else B(int(i == j)) - N[j] * (B(1) / (d * (d - 1)) + 2 * P[i][j])
        )
    )
    t = [u[1] for u in R]
    M = mat(lambda i, j: sum(N[k] * R[k][i] * t[k] * R[k][j] for k in I))
    return R, t, M


# The pentagon, including the possibly marked trivalent vertex.
def solve(B, A, n):
    l = 0
    idx = []
    for i in range(n):
        k = next((j for j in range(l, len(A)) if not A[j][i].is_zero()), None)
        if k == None:
            continue
        A[k], A[l] = A[l], A[k]
        u = A[l]
        z = 1 / u[i]
        u = A[l] = [c * z for c in u]
        for j, v in enumerate(A):
            if j != l and not v[i].is_zero():
                a = v[i]
                for k in range(i, n + 1):
                    v[k] -= u[k] * a
        idx.append(i)
        l += 1
    return idx, A[:l], any(not v[n].is_zero() for v in A[l:])


def lin(B, R, t, M, s, N=N):
    I = range(len(N))
    V = {}

    def edge(i, j):
        return (i != 0 and j != 0 and {i, j} != {2, 4}) or (i + j == 1)

    def key(i, j, k, w):
        if not edge(i, j) or not edge(k, j):
            return -1, B(0)
        if i == 1 or k == 1:
            return -1, (s if w == 1 else B(1)) * t[j] * M[j][k if i == 1 else i]
        if j == 1:
            return -1, (s if w == 0 else B(1)) * N[i] * t[i] * t[k] * R[i][k]
        name = (min(i, k), j, max(i, k), w)
        return V.setdefault(name, len(V)), B(1)

    D = {
        (i, j, k, w): key(i, j, k, w)
        for i, j, k in product(I, repeat=3)
        for w in range(2)
    }
    A = []
    for i, j, k in product(I, repeat=3):
        if not edge(j, k):
            continue
        a = [B(0)] * (len(V) + 1)
        l, z = D[i, j, k, 0]
        a[l] += z
        for h in I:
            l, z = D[h, k, j, 1]
            a[l] -= z * R[h][i]
        A.append(a)
    n = len(V)
    piv, mat, inc = solve(B, A, n)
    free = [i for i in range(n) if i not in piv]

    def get(j, W=None):
        w = D[j]
        l, v = w
        if l == -1:
            return v if W == None else B(0)
        if l in free:
            return B(int(l == W))
        return -mat[piv.index(l)][-1 if W == None else W]

    def block(j, W=None):
        def elem(i, k, w, r):
            if w == r:
                return get((i, j, k, w), W)
            return (s if w else B(1)) * M[i][j] if i == k and W == None else B(0)

        return [
            [elem(i, k, w, r) for r in range(2) for k in I] for w in range(2) for i in I
        ]

    return locals()


def rank(B, M):
    return len(solve(B, [r + [B(0)] for r in M], len(M[0]))[0])


def block(I, j, f=None):
    M = I["M"]
    B = I["B"]
    F = I["block"]
    n = len(M)
    S = [i for i in range(n) if I["edge"](i, j)]
    if any(M[i][j].is_zero() for i in S):
        return None
    H = F(j, f)
    return (
        S,
        [M[i][j] for i in S],
        [[H[a][b] for b in S] for a in S],
        [[H[n + a][n + b] for b in S] for a in S],
    )


def rel(I, j, f, g):
    v = block(I, j, f)
    if v == None:
        return
    S, L, H, _ = v
    K = block(I, j, g)[-1]
    m = range(len(L))
    B = I["B"]
    s = I["s"]
    return [
        sum(H[i][k] * K[k][l] / L[k] for k in m)
        - (s * L[i] if i == l and f == g == None else B(0))
        for i in m
        for l in m
    ]


def system(I, js=(2, 3, 4)):
    F = [None] + I["free"]
    T = []
    for j in js:
        if not block(I, j):
            continue
        X = []
        for a, b in comb(F, 2):
            z = rel(I, j, a, b)
            if a != b:
                z = [p + q for p, q in zip(z, rel(I, j, b, a))]
            X.append(z)
        T += list(map(list, zip(*X)))
    return T


def red(B, T):
    if not T:
        return [], []
    n = len(T[0])
    h, k, _ = solve(B, [t + [B(0)] for t in T], n)
    return h, [t[:-1] for t in k]


def rank_obstructions(output, marked):
    counts = [0, 0, 0]
    for B, z, poly, m in residues(output):
        R, t, M = data(B, z)
        assert M[2][4].is_zero()
        assert t[1].is_zero() == marked
        for h in ([1, 499501, 500501] if marked else [1]):
            s = B(h)
            assert s**3 == B(1)
            I = lin(B, R, t, M, s)
            assert I["n"] == 64 and not I["inc"]
            free = I["free"]
            r = len(free)
            counts[r] += poly.degree() * m
            F = I["block"]
            if marked:
                assert r == 0 and rank(B, F(2)) == 5
                continue
            if r:
                T = system(I)
                top = [t[1 + r :] for t in T]
                assert len(red(B, top)[0]) == r * (r + 1) // 2
                if r == 2:
                    assert red(B, T)[1][0] == [B(1)] + [B(0)] * 5
                    continue
            assert any(
                rank(B, F(j)) > limit and all(rank(B, F(j, i)) == 0 for i in free)
                for j, limit in [(2, 4), (3, 5), (4, 4), (5, 6)]
            )
    assert counts == ([198, 0, 0] if marked else [70, 56, 28]), counts


def residue_cases():
    start, C, conv, _ = projection()
    vals = {c: modtext(conv(h)) for c, h in C.items()}

    def check(key, nonzero, target, post=""):
        src = start(p, more=key)
        src += "size(GG);dim(GG);vdim(GG);\n"
        for c in nonzero:
            src += "vdim(std(GG," + vals[c] + "));\n"
        src += post + "quit;"
        out = run(src).splitlines()
        assert int(out[2]) == target and all(
            r == "0" for r in out[3 : 3 + len(nonzero)]
        ), (key, out[:5])
        return "\n".join(out[:3] + out[3 + len(nonzero) :])

    powers = """int t;for(t=1;t<=10;t++){string(reduce(var(t),GG));}
    poly r=z11+7*z12+2*z13-4*z14+5*z22-8*z23+15*z24-2*z33+17*z34+18*z44;
    int j;poly w=1;
    for(j=0;j<=vdim(GG);j++){string(w);w=reduce(w*r,GG);}
    """
    for key, number in [("a", 66), ("e", 154)]:
        output = check(key, "g", number, powers)
        rank_obstructions(output, key == "a")
        print("Verified the rank obstruction for", key, flush=True)
    for key, nonzero, number in [("m", "gnw", 184), ("n", "gz", 184), ("z", "g", 416)]:
        check(key, nonzero, number)
        print("Verified residue dimensions for", key, flush=True)
    # E vanishes in the full quotient with both negative-sign equations.
    assert (
        check("zw", "", 84, "reduce(" + vals["e"] + ",GG);\n").splitlines()[-1] == "0"
    )


if __name__ == "__main__":
    low_cases()
    boundary()
    residue_cases()
    finite_points()
    print("Monster: rank-two calculation complete.")
