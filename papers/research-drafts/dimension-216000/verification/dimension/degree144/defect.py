"""Homogeneous defect-two blocks at five and seven.

Run active.py first. It imports this module and writes the finite input
for contact.cpp. All matrices here act on orbit indicators. The order is
neutral orbits, active orbits of twist order p, and higher-order orbits.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd, isqrt


def residue(p, x):
    return (x + p//2) % p - p//2


def compressions(p, scalar, stats):
    """Generate the neutral matrix A with its orbit sizes and residues."""
    types = []
    for m in range(1, p):
        if (p-1) % m:
            continue
        for r in range(1, p//2+1):
            for a in range(-1, p+1):
                if (a - m*scalar*r*r) % p == 0:
                    types.append((m, r, a, (p-a)*(a+1)))
    edges = {}
    for i, (m, r, _, b) in enumerate(types):
        for j, (n, s, _, d) in enumerate(types):
            g = gcd(m, n)
            factor = m*n//(g*g)
            edges[i, j] = [
                (factor*k*k, n//g*k, m//g*k)
                for k in range(-(p+1)//2, (p+1)//2+1)
                if (k - g*scalar*r*s) % p == 0 and factor*k*k <= min(b, d)
            ]

    def visit(indices, A, residual, size):
        n = len(indices)
        if n:
            square = [[sum(A[i][k]*A[k][j] for k in range(n))
                       for j in range(n)] for i in range(n)]
            cubic = all(sum(square[i][k]*A[k][j] for k in range(n)) ==
                        (p-1)*square[i][j]+p*A[i][j]
                        for i in range(n) for j in range(i+1))
            # A nonzero residual needs at least one orbit of higher order.
            extra = (p-1)//2 * (p if any(residual) else 1)
            if cubic and size+extra <= p*p:
                stats['neutral'] += 1
                yield [types[i][:2] for i in indices], A, square
        first = indices[-1] if n else 0
        for j in range(first, len(types)):
            m, _, a, d = types[j]
            if size+m+(p-1)//2 > p*p:
                continue
            for E in product(*(edges[i, j] for i in indices)):
                t = d - sum(item[0] for item in E)
                if t < 0 or any(e[0] > z for z, e in zip(residual, E)):
                    continue
                B = [row + [e[1]] for row, e in zip(A, E)]
                B.append([e[2] for e in E] + [a])
                R = [z - e[0] for z, e in zip(residual, E)] + [t]
                yield from visit(indices + [j], B, R, size+m)
    yield from visit([], [], [], 0)


def active_rows(p, scalar, info, A, square, wild):
    """Factor one of the two Gram matrices as weighted outer products."""
    n = len(A)
    sizes = [m for m, _ in info]
    if wild:
        H = [[sizes[i]*p*((p if i == j else 0) + (p-1)*A[i][j] - square[i][j])
              for j in range(n)] for i in range(n)]
    else:
        H = [[sizes[i]*(p-1)*(square[i][j]-p*A[i][j])
              for j in range(n)] for i in range(n)]
    if not H[0][0]:
        if not any(map(any, H)):
            yield []
        return
    budget = p*p-sum(sizes)
    lengths = ((p-1)*p//2, (p-1)*p)
    if not wild:
        lengths = ((p-1)//2, p-1) + lengths
    rows = []
    for m in lengths:
        if m > budget:
            continue
        for r in range(1, p//2+1):
            choices = []
            for i, (w, u) in enumerate(info):
                lim = isqrt(H[i][i]//m)
                choices.append([a for a in range(-lim, lim+1)
                                if (a - w*scalar*r*u) % p == 0 and m*a % w == 0])
            for row in product(*choices):
                if all(sum(x*y for x, y in zip(row, col)) == (0 if wild else -a)
                       for a, col in zip(row, zip(*A))):
                    rows.append((m, r, row))

    def visit(start, K, used, left):
        if not K[0][0]:
            if not any(map(any, K)):
                yield used
            return
        for i in range(start, len(rows)):
            m, _, row = rows[i]
            if m > left or any(m*a*a > K[j][j] for j, a in enumerate(row)):
                continue
            H2 = [[h-m*a*b for h, b in zip(line, row)] for line, a in zip(K, row)]
            if any(H2[j][l]**2 > H2[j][j]*H2[l][l]
                   for j in range(n) for l in range(j)):
                continue
            yield from visit(i, H2, used+[rows[i]], left-m)
    yield from visit(0, H, [], budget)


def cost(p, scalar, i, j):
    """A lower bound on (p-1) times the mean squared norm of one entry."""
    m, r = i
    n, s = j
    a = abs(residue(p, scalar*r*s))
    g = gcd(m, n)
    if g == 1:
        return a*a*(p-1)
    if p == 7 and g == 2:
        return (0, 1, 4, 2)[a]*(p-1)
    return a*(p-a)


@lru_cache(None)
def blocks(p):
    stats = Counter()
    data = []
    for scalar in range(1, p):
        for info, A, square in compressions(p, scalar, stats):
            choices = (active_rows(p, scalar, info, A, square, kind)
                       for kind in (False, True))
            for T, W in product(*choices):
                labels = info + [(m, r) for m, r, _ in T+W]
                if sum(m for m, _ in labels) > p*p or not T+W:
                    continue
                stats['gram'] += 1
                if any(sum(j[0]*cost(p, scalar, i, j) for j in labels) > p*p*(p-1)
                       for i in labels):
                    continue
                stats['cost'] += 1
                rows = [tuple(row) for row in A] + [row for _, _, row in T+W]
                data.append((len(A), len(T), len(W), tuple(labels), tuple(rows)))
    print('prime', p, 'compressions', sorted(stats.items()))
    return tuple(data)


def dot(row, vector):
    return sum(a*b for a, b in zip(row, vector))


def inverse_neutral(p, n, rows, M, v):
    """Neutral coordinates of Q v / p^2 via the weighted transpose."""
    z = []
    for i in range(n):
        y = sum(m*row[i]*x for m, row, x in zip(M, rows, v))
        if y % (p*p*M[i]):
            return None
        z.append(y//(p*p*M[i]))
    return tuple(z)


def active_degrees(p):
    """For a block of dyadic-active labels take |h| dividing 8q."""
    q = 35//p
    values = [x*y for x in (1, 2, 4, 8) for y in (1, -1, q, -q)]
    allowed = {r: [x for x in values if x % p == r] for r in range(1, p//2+1)}
    for n, t, w, labels, rows in blocks(p):
        M = tuple(m for m, r in labels)
        choices = [allowed[r] for m, r in labels]
        for d in product(*choices[:n]):
            b = tuple(-dot(row, d) for row in rows[n:n+t])
            if any(x not in L for x, L in zip(b, choices[n:n+t])):
                continue
            if any(dot(row, d) for row in rows[n+t:]):
                continue
            for c in product(*choices[n+t:]):
                h = d+b+c
                z = inverse_neutral(p, n, rows, M, h)
                if z is None or any(y % x for x, y in zip(d, z)):
                    continue
                if all(x == dot(row, z) for row, x in zip(rows, h)):
                    yield n, M, rows, h, z+(0,)*(t+w)

