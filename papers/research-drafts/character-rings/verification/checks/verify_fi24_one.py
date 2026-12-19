"""Rank one, two-value cases and rank three for Fi24' (GAP F3+).
Python 3.11+, assertions enabled. Requires python-flint (tested with 0.9.0),
SymPy (1.14.0) and the executable Singular (4.4.1) on PATH.
"""

import subprocess

from itertools import product
from math import lcm, prod
import sympy as sp
from flint import (
    fmpq as Q,
    fmpq_poly as F,
    fmpq_mpoly_ctx as ctx,
    nmod_poly as nmp,
)

N = [1, 8671, 57477, 1666833, 4864431, 32715683, 35873145]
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


def points(part):
    a = F([0, 1])
    if len(set(part)) == 1:
        return a - Q(d - 2, d - 1), [F([-Q(1, d - 1)])] * 5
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
    bottom = part == "00000"
    A = ctx.get(("r", "i", "j", "k", "l") if bottom else ("r", "i", "j", "k"))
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
    dr = [None] * 5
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
    x, y, z, w, h = t[2:]
    u, v = (mom(i) for i in range(4, 6))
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
    M = dot(Z, op(G, Z)) - 2 * mul(gg, dot(col(z), Z), z) + mul(z, gg, gg) / N[4]
    S = mul(y + w, a, x, 1 - x) - mul(y, w, 1 - nm(x * x))
    p = op(adj, [1 - nm(x * x), mul(a, x, 1 - x), S])
    H = [-p[0], X[0] - p[1] - mul(x, x, gg) / d, X[1] - p[2], X[2]]

    def ev(t):
        return H[0] + mul(H[1], t) + mul(H[2], t, t) + mul(H[3], t, t, t)

    return f, [f2, ev(x) - mul(x, gg) / N[2], ev(z), ev(h), M]


def strp(p):
    return str(p).replace(" ", "")


def script(part, k=12, prime=0):
    f, H = jets(part, k)
    if part == "00000":
        u = f"ring R={prime},(i,j,k,l),ds;\n"
    else:
        u = (
            f"ring R=({prime},r),(i,j,k),ds;\nminpoly="
            + strp(f).replace("x", "r")
            + ";\n"
        )
    for n, h in zip("ABEMZ", H):
        if part == "00000":
            assert not h or h.degrees()[0] == 0
        u += "poly " + n + "=" + strp(h) + ";\n"
    u += f"ideal J=std(ideal(A,B,E,M,Z)+maxideal({k+1}));vdim(J);\n"
    return u + "quit;\n"


def finite_points():
    total = 0
    for m in range(16):
        part = bin(m)[2:].zfill(5)
        h, t = points(part)
        a = F([0, 1])
        assert len(h.factor()[1]) == 1 and h.factor()[1][0][1] == 1
        assert all(int(c.q) % p for w in [h] + t for c in w)
        red = lambda w: nmp([int(c.p) * pow(int(c.q), -1, p) % p for c in w], p)
        g = red(h)
        assert g.gcd(g.derivative()).degree() == 0
        assert g.gcd(red(a)).degree() == 0
        if part != "00000":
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

        if part == "00000":
            k, n = 9, 32
        elif part[1] == part[3]:
            k, n = 5, 2
        elif part in ("00010", "01000"):
            k, n = 5, 10
        else:
            k, n = 5, 8
        assert h.degree() == (1 if not m else 4)
        assert int(run(script(part, k))) == n, part
        total += h.degree() * n
    assert total == 360
    print("Affine multiplicities in characteristic zero", total, flush=True)


def abstract():
    A = ctx.get(("a", "x", "y", "z", "w", "h", "u", "v", "s"))
    a, x, y, z, w, h, u, v, s = A.gens()
    b = a * a
    l = d + 1
    N2 = N[2]
    f = u / (2 * d)
    adj = [
        [(1 + a) * f - b * b, b - f, b - 1 - a],
        [b - f, l * f - 1, 1 - l * b],
        [b - 1 - a, 1 - l * b, l * (1 + a) - 1],
    ]
    gg = d * (l * adj[0][0] + adj[1][0] + adj[2][0])

    def dot(x, y):
        return sum(j * k for j, k in zip(x, y))

    def op(M, x):
        return [dot(r, x) for r in M]

    col = lambda t: [1, t, t * t]
    X = op(adj, col(x))
    Z = op(adj, col(z))
    G = [
        [2 * d + d * d, 2 * d + d * a, d * b + d],
        [2 * d + d * a, d * b + d * a * (2 * a + 1), u + d * a**3],
        [d * b + d, u + d * a**3, v],
    ]
    M = dot(Z, op(G, Z)) - 2 * gg * dot(col(z), Z) * z + z * gg**2 / N[4]
    S = (y + w) * a * x * (1 - x) - y * w * (1 - x * x)
    p = op(adj, [1 - x * x, a * x * (1 - x), S])
    H = [-p[0], X[0] - p[1] - x * x * gg / d, X[1] - p[2], X[2]]

    def ev(t):
        return H[0] + H[1] * t + H[2] * t * t + H[3] * t * t * t

    def hom(f, k):
        def lev(m):
            return (*m[:-1], k - dot(m, (1, 1, 1, 1, 1, 1, 4, 5, 0)))

        return A.from_dict({lev(m): c for m, c in f.terms()})

    return A, [hom(ev(x) - x * gg / N2, 7), hom(ev(z), 7), hom(ev(h), 7), hom(M, 12)]


def jetpoly(F, v, k):
    A = F[0].context()
    J = [j for j in range(A.nvars()) if j not in v]
    U = ctx.get(tuple(A.names()[j] for j in J))
    out = []
    for f in F:
        m = {}
        for w, c in f.terms():
            h = tuple(w[i] for i in v)
            if sum(h) > k:
                continue
            b = tuple(w[i] for i in J)
            m.setdefault(h, {})[b] = c
        out.append({r: U.from_dict(f) for r, f in m.items()})
    return out


def multideg(k):
    return sorted(
        [v for v in product(range(k + 1), repeat=3) if sum(v) <= k],
        key=lambda v: (sum(v), v),
    )


def rank(H, k):
    M = multideg(k)
    rows = []
    for h in H:
        for m in M:
            b = {
                tuple(x + y for x, y in zip(m, t)): v
                for t, v in h.items()
                if sum(m) + sum(t) <= k
            }
            if b:
                rows.append(b)
    rk = 0
    for v in M:
        j = min(
            (j for j, r in enumerate(rows) if v in r),
            key=lambda j: (len(rows[j][v]), len(rows[j])),
            default=None,
        )
        if j is None:
            continue
        rk += 1
        R = rows.pop(j)
        a = R[v]
        out = []
        for r in rows:
            if v not in r:
                out.append(r)
                continue
            b = r[v]
            h = a.gcd(b)
            w = a // h
            z = b // h
            S = {
                t: w * r.get(t, 0) - z * R.get(t, 0)
                for t in r.keys() | R.keys()
                if t != v
            }
            S = {t: s for t, s in S.items() if s}
            if not S:
                continue
            g = next(iter(S.values()))
            for q in S.values():
                g = g.gcd(q)
                if g == 1:
                    break
            out.append({u: p // g for u, p in S.items()})
        rows = out
    return len(M) - rk


def infinity():
    A, H = abstract()
    a, x, y, z, w, h, u, v, s = A.gens()
    t = list(A.gens())
    for i, (q, I, k, n) in enumerate(
        [
            (0, (1, 0, 8), 1, 2),
            (0, (1, 3, 8), 2, 4),
            (2 * z, (1, 0, 8), 1, 2),
            (0, (1, 6, 8), 4, 7),
            (0, (0, 6, 8), 3, 4),
            (y, (0, 6, 8), 0, 1),
            (w, (0, 6, 8), 0, 1),
        ]
    ):
        t[0] = a + q
        J = [f.compose(*t) for f in H]
        P = jetpoly(J, I, k)
        assert rank(P, k) == n
    print("Boundary jet bounds checked", flush=True)


def projective():
    T = ctx.get(("a", "x", "y", "z", "h"))
    a, x, y, z, h = T.gens()

    def data(s):
        w = -(s + d * a + N[2] * x + N[3] * y + N[4] * z + N[6] * h) / N[5]
        t = [s, a, x, y, z, w, h]

        def mom(i):
            return sum(n * r**i for n, r in zip(N, t))

        u, v = mom(4), mom(5)
        A, H = abstract()
        eq = [mom(2) - d * s * s, mom(3) - d * a * a * s] + [
            f.compose(*t[1:], u, v, s) for f in H
        ]
        return w, u, eq

    w, u, eq = data(T.constant(0))
    assert (
        run(
            "ring RR="
            + str(p)
            + ",(a,x,y,z,h),dp;ideal I="
            + ",".join(map(modtext, eq + [h]))
            + ";dim(std(I));quit;"
        )
        == "0"
    )
    pairs = [(x, a), (x, z), (x, a - 2 * z), (x, u), (a, u), (a - y, u), (a - w, u)]
    from itertools import permutations

    for i, (l, m) in enumerate(pairs):
        fs = eq[:2] + [l, m, h - 1]
        J = [[f.derivative(k) for k in range(5)] for f in fs]
        det = sum(
            (-1) ** sum(j > k for q, j in enumerate(P) for k in P[q + 1 :])
            * prod(J[q][j] for q, j in enumerate(P))
            for P in permutations(range(5))
        )
        assert finite_ideals(T, fs) == (6 if i < 3 else 24)
        assert finite_ideals(T, fs + [det]) == 0
        for l1, m1 in pairs[:i]:
            assert finite_ideals(T, fs + [l1, m1]) == 0
    print("Disjoint simple cuts at infinity checked", flush=True)
    w, u, eq = data(T.constant(1))
    R = ctx.get(("a", "x", "y", "z", "s"))

    def hom(f):
        return R.from_dict(
            {(*m[:4], f.total_degree() - sum(m)): c for m, c in f.terms()}
        )

    assert [f.total_degree() for f in eq] == [2, 3, 7, 7, 7, 12]
    fs = [hom(f) for f in eq]
    for k in (4, 5):
        assert finite_ideals(R, fs + [R.gen(4) ** k]) == 360
    print("Closed fiber boundary length 360", flush=True)
    assert finite_ideals(T, eq) == 360
    print("Closed fiber affine length 360", flush=True)


def degenerate():
    a = F([0, 1])
    l = d + 1
    zero = F([])
    one = F([1])
    z = (-one - d * a) / (d * d - 1 - d)
    g = (1 + d * a**2 + (d * d - 1 - d) * z**2 - d).gcd(
        1 + d * a**3 + (d * d - 1 - d) * z**3 - d * a * a
    )
    assert g == a - Q(d - 2, d - 1)
    z = -Q(1, d - 1)
    assert (1 - z) / d**2 + z * z / d
    inds = [(2, 2), (2, 4), (2, 6), (4, 4)]
    for j in range(1, 16):
        part = bin(j)[2:].zfill(5)
        m, T = points(part)
        t = [one, a] + T
        g, inv, _ = (d * (d + l * a)).xgcd(m)
        assert g == 1
        b = [F([l])] + [one] * 6
        cf = [u + int(i == 1) for i, u in enumerate(t)]

        def r(i, k):
            return (
                (b[i] * ((1 + a) * b[k] - cf[k]) + cf[i] * (l * cf[k] - b[k])) * inv
                - Q(i == k, N[k])
            ) % m

        def A(i, j):
            return sum(n * t[k] * r(k, i) * r(k, j) for k, n in enumerate(N)) % m

        assert A(2, 2)
        if part.count("0") == 1:
            continue
        U = ctx.get(("x", "y", "c", "e", "r"))
        x, y, c, e, r0 = U.gens()
        v = [U.constant(0), U.constant(0), U.constant(1), None, None, None, None]
        V = [y, x]
        for ch in "01":
            ids = [k + 2 for k, w in enumerate(part) if w == ch]
            last = ids.pop()
            for k in ids:
                if k != 2:
                    v[k] = V.pop()
            v[last] = -sum((N[k] * v[k] for k in ids), U.constant(0)) / N[last]
        assert not V and v[2] == 1

        def lift(t):
            return sum((r0**i * y for i, y in enumerate(t)), U.constant(0))

        W = sum(n * z * z for n, z in zip(N, v))
        G = sum(n * z * z * lift(q) for n, z, q in zip(N, v, t))
        fs = [W * c - 1, G * c - e] + [
            lift(A(i, k)) + 2 * c * v[i] * v[k] * (2 * e - lift(t[i] + t[k]))
            for i, k in inds
        ]
        src = (
            "ring R=(0,r),(x,y,c,e),dp;minpoly="
            + strp(m).replace("x", "r")
            + ";ideal J="
            + ",".join(map(strp, fs))
            + ";vdim(std(J));quit;"
        )
        assert run(src) == "0", part
    print("Degenerate rotations excluded", flush=True)


def one():
    T = ctx.get(("a", "x", "y", "z", "w"))
    a, x, y, z, w = T.gens()
    t = [T.constant(0), a, x, y, z, w]
    t.append(-sum(n * v for n, v in zip(N, t)) / N[6])
    C = Q(d + 1, 4 * d * (d - 1))
    J = Q(1, 4 * d * (d - 1) ** 2)
    A = Q(1, d * (d - 1))

    def mom(k):
        return sum(n * v**k for n, v in zip(N, t))

    fs = [mom(2) - a, mom(3) - a * (a - C)] + [
        J * a
        + t[i] * t[k] * (t[i] + t[k] - a + 2 * C)
        - int(i == k) * (A * a + 2 * t[i] ** 2) / (4 * N[i])
        for i, k in [(2, 2), (2, 4), (2, 6), (4, 4)]
    ]
    src = (
        "ring RR=0,(a,x,y,z,w),dp;ideal I="
        + ",".join(modtext(f, 0) for f in fs)
        + ";ideal G=std(I);reduce(a^8,G);quit;"
    )
    assert run(src) == "0"
    print("Rank one excluded", flush=True)


if __name__ == "__main__":
    finite_points()
    degenerate()
    one()
    infinity()
    projective()
    print("Exceptional cases and rank-three calculation checked.")
