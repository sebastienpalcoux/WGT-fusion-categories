"""Necessary prime and ratio conditions for the exceptional seven-block supports."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, lcm


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def denominator(rows, required):
    """Every row in rows annihilates v. Each required row is nonzero on v.
    Return an integer divisible by any possible characteristic.
    Zero means that no restriction was found.
    """
    k, n = len(rows[0]), len(rows)
    basis = []

    def reduce(row):
        for j, b in basis:
            if row[j]:
                row = [x - row[j]*y for x, y in zip(row, b)]
        return row

    for i, row in enumerate(rows):
        x = reduce(list(map(Q, row)) + [Q(i == j) for j in range(n)])
        j = next((j for j in range(k) if x[j]), None)
        if j is not None:
            basis.append((j, [u/x[j] for u in x]))
            if len(basis) == k:
                break
    d = 0
    for row in required:
        x = reduce(list(map(Q, row)) + [Q(0)]*n)
        if not any(x[:k]):
            d = gcd(d, lcm(*(u.denominator for u in x[k:])))
            if d == 1:
                break
    return d


def restrictions(C, K, i, j):
    R = [a for a in K if a != i and a != j]
    data = []
    for k in range(len(R), 0, -1):
        for Z in combinations(R, k):
            cols = [[r[b] for b in Z] for r in C]
            O = [cols[i], cols[j]]
            T = list(zip(*(cols[a] for a in Z)))
            for _ in range(1, k):
                O.extend([[dot(v, col) for col in T] for v in O[-2:]])
            V = [[int(a == b) for b in Z] for a in Z] + [cols[a] for a in (0,) + Z]
            d = denominator(O, V)
            if d == 0:
                return None
            data.append((Z, O, d))
    return data


def solutions(A, p):
    """All solutions modulo the prime p to the augmented system A."""
    k = len(A[0])-1
    rows = [[x % p for x in row] for row in A]
    pivots, free = [], []
    for j in range(k):
        r = len(pivots)
        a = next((i for i in range(r, len(A)) if rows[i][j]), None)
        if a is None:
            free.append(j)
            continue
        rows[r], rows[a] = rows[a], rows[r]
        y = pow(rows[r][j], -1, p)
        rows[r] = [x*y % p for x in rows[r]]
        for i in range(len(A)):
            if i != r and rows[i][j]:
                rows[i] = [(x-rows[i][j]*y) % p for x, y in zip(rows[i], rows[r])]
        pivots.append(j)
    if any(row[-1] for row in rows[len(pivots):]):
        return
    for values in product(range(p), repeat=len(free)):
        v = [0]*k
        for j, x in zip(free, values):
            v[j] = x
        for j, row in zip(pivots, rows):
            v[j] = (row[-1] - sum(row[t]*v[t] for t in free)) % p
        yield v


def prime_factors(d):
    p = 2
    while p*p <= d:
        if d % p == 0:
            yield p
            while d % p == 0:
                d //= p
        p += 1
    if d > 1:
        yield d


def transport(C, d, z, p, q):
    """Apply the partition lemma to residues modulo q=p or q=p^2."""
    v = [gcd(x, q) for x in d]
    if any(x % e for x, e in zip(z, v)):
        return False
    inv = {j: pow(x//v[j], -1, p) for j, x in enumerate(d) if x}
    color = {j: z[j]//v[j] * y % p for j, y in inv.items()}
    while True:
        groups = {}
        for j, c in color.items():
            groups.setdefault(c, []).append(j)
        new = {j: [c] for j, c in color.items()}
        for S in groups.values():
            for i, row in enumerate(C):
                b = sum(row[j]*d[j] for j in S)
                if b % v[i]:
                    return False
                if i in inv:
                    new[i].append(b//v[i] * inv[i] % p)
        color = {j: tuple(c) for j, c in new.items()}
        if len(set(color.values())) == len(groups):
            return True


def common_prime_data(C, K):
    """Include every possible vector that can contribute to a tested pair."""
    dim = len(C)
    pairs, profiles = [], {}
    for i, j in combinations(range(1, dim), 2):
        R = restrictions(C, K, i, j)
        if R is None:
            continue
        pairs.append((i, j))
        for Z, O, bound in R:
            for p in prime_factors(bound):
                if p in (2, 3, 7):
                    continue
                system = [row+[0] for row in O] + [[C[0][b] for b in Z]+[1]]
                for s in solutions(system, p):
                    if not all(s):
                        continue
                    z = [0]*dim
                    for b, x in zip(Z, s):
                        z[b] = x
                    d = [dot(row, z) % p for row in C]
                    assert d[0] == 1 and d[i] == d[j] == 0
                    if transport(C, d, z, p, p):
                        profiles.setdefault(p, set()).add((tuple(d), tuple(z)))
    for p in (2, 3):
        q = p*p
        a = next((i for i in K if C[0][i] % p), None)
        if a is None:
            return pairs, None
        I = [k for k in K if k != a]
        inv = pow(C[0][a], -1, q)
        for x in product(range(q), repeat=len(I)):
            z = [0]*dim
            for k, y in zip(I, x):
                z[k] = y
            z[a] = (1-sum(C[0][i]*z[i] for i in I))*inv % q
            d = [dot(row, z) % q for row in C]
            if not any(d[i] % p == d[j] % p == 0 for i, j in pairs):
                continue
            if transport(C, d, z, p, q):
                profiles.setdefault(p, set()).add((tuple(d), tuple(z)))
    return pairs, profiles


def progressions(C, K, n):
    """Return congruence classes on h_i, ordered by K minus the vacuum."""
    assert all(n[i] == 1 or n[j] == 1 for i, j in combinations(range(1, len(n)), 2))
    # Here C starts with high row divided by seven. Restore that row.
    A = C[:-1] + [[7*x for x in C[-1]]]
    pairs, profiles = common_prime_data(A, K)
    if profiles is None:
        return len(pairs), []
    R = (1 << len(pairs))-1
    masks = {}
    for p, vectors in profiles.items():
        q = p*p if p < 5 else p
        for d, z in vectors:
            weak = sum(1 << k for k, (i, j) in enumerate(pairs) if d[i] % p == d[j] % p == 0)
            full = sum(1 << k for k, (i, j) in enumerate(pairs) if d[i] == d[j] == 0)
            if not weak:
                continue
            entry = []
            for i in K[1:]:
                v = gcd(d[i], q)
                b = q//v
                c = 7 if i == len(n)-1 else 1
                a = (c * (z[i]//v) * pow(d[i]//v, -1, b)) % b
                entry.append((a, b))
            masks.setdefault(p, {}).setdefault((weak, full), set()).add(tuple(entry))

    def cover(choices):
        weak = full = 0
        for w, f in choices:
            full |= f | (weak & w)
            weak |= w
        return full == R

    results = set()
    for size in range(len(masks)+1):
        for primes in combinations(masks, size):
            for selected in product(*(masks[p] for p in primes)):
                if not cover(selected):
                    continue
                if any(cover(selected[:j]+selected[j+1:]) for j in range(size)):
                    continue
                for assignment in product(*(masks[p][s] for p, s in zip(primes, selected))):
                    combined = []
                    for i in range(len(K)-1):
                        r, t = 0, 1
                        for vec in assignment:
                            a, b = vec[i]
                            r += t*((a-r)*pow(t, -1, b) % b)
                            t *= b
                        combined.append((r, t))
                    results.add(tuple(combined))
    return len(pairs), sorted(results)
