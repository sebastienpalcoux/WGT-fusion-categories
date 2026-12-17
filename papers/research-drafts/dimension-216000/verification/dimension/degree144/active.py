"""Joint fifth and seventh restrictions on dyadic-active labels.

Run with Python 3. The output file contact.in is consumed by contact.cpp.
All degrees on these blocks are normalized by 315.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from defect import active_degrees, blocks, dot, inverse_neutral


def joint_records(p, data, ratios):
    q = 35//p
    for n, M, A, h, z in data:
        def pack(k, v, q_active):
            # Signed h, k = 16 W_2 e_0, z = Q_p h/p^2, v = Q_q h/q^2.
            table = []
            for i, (x, b, c, d) in enumerate(zip(h, k, z, v)):
                if x % q == 0 and c != b*q:
                    return
                sign = 1 if x > 0 else -1
                status = (abs(x), sign*b, sign*c, sign*d, i >= n, q_active)
                if p == 7:
                    status = status[:2] + (status[3], status[2], status[5], status[4])
                table.append(status)
            yield n, M, A, h, tuple(table)

        zeros = (0,)*len(h)
        if all(x % q for x in h):
            yield from pack(zeros, zeros, True)
        unique = tuple(sorted(set(A)))
        ids = [unique.index(row) for row in A]
        for residue in range(p):
            choices = []
            for x in h:
                if x % q == 0:
                    opts = [x//q] if (x//q-residue*x) % p == 0 else []
                else:
                    opts = [a*x for a in ratios[abs(x)] if (a-residue) % p == 0]
                choices.append(set(opts))
            if not all(choices):
                continue
            # Repeated rows of A give identical entries of v = Q_p k.
            options = [sorted(set.intersection(*(C for C, j in zip(choices, ids) if j == i)))
                       for i in range(len(unique))]
            for selected in product(*options):
                v = tuple(selected[j] for j in ids)
                if sum(m*y*y for y, m in zip(v, M)) > 255*p*p:
                    continue
                k = inverse_neutral(p, n, A, M, v)
                if k is None or any(y and ((x & -x) > 4 or (y & -y) != (x & -x))
                                    for x, y in zip(h, k)):
                    continue
                if any(dot(row, k) != value for row, value in zip(A, v)):
                    continue
                yield from pack(k+(0,)*(len(h)-n), v, False)


def match():
    data = {p: list(active_degrees(p)) for p in (5, 7)}
    ratios = {p: defaultdict(set) for p in data}
    for p in data:
        for n, M, A, h, z in data[p]:
            for x, y in zip(h[:n], z):
                ratios[p][abs(x)].add(y//x)
    records = {}
    for p in data:
        records[p] = list(joint_records(p, data[p], ratios[35//p]))
        print('prime', p, 'degree choices', len(data[p]), 'joint choices', len(records[p]))
    while True:
        entries = {p: {s for row in D for s in row[-1]} for p, D in records.items()}
        before = sum(map(len, records.values()))
        for p, rows in records.items():
            q = 35//p
            records[p] = [row for row in rows
                          if all(s[0] % q == 0 or s in entries[q] for s in row[-1])]
        if sum(map(len, records.values())) == before:
            break
    print('matched choices', *(len(D) for D in records.values()))
    possible = set()
    for n, M, A, h, table in records[5]:
        if any(s[1] for s in table):
            possible.update(s for s in table if s[0] == 4 and s[1] == 0 and not s[5])
    assert {(s[2], s[3]) for s in possible} == {(0, -4), (0, 4), (12, -8)}
    assert all(s[3] != -8 or not s[4] for s in possible)
    assert all(m <= 2 for row in records[7] for m, s in zip(row[1], row[-1])
               if s in possible)
    print('contacts', sorted(possible))
    return records[5], possible


def intersections(records, possible):
    """One active intersection with a fifth block at a time."""
    out = defaultdict(set)
    for n, M, A, h, table in records:
        R = [i for i, s in enumerate(table) if s[1]]
        if not R:
            continue
        # Transport of K_5 d_P.
        v = [sum(row[i]*h[i] for i in R) for row in A]
        if any(a % (x & -x) for a, x in zip(v, h)):
            continue
        lp = {v[i]//(h[i] & -h[i]) % 2 for i in R}
        if len(lp) != 1:
            continue
        lp = next(iter(lp))
        for sig in possible.intersection(table):
            target = [i for i, s in enumerate(table) if s == sig]
            for count in range(1, min(4, len(target))+1):
                for J in combinations(target, count):
                    lf = {v[i]//4 % 2 for i in J}
                    if len(lf) != 1:
                        continue
                    lf = next(iter(lf))
                    for m in range(1, max(M[i] for i in J)+1):
                        if any(M[i] % m for i in J) or (sig[4] and m % 2):
                            continue
                        size = sum(M[i]//m for i in J)
                        if size > 4:
                            continue
                        # Signed coordinates of m times the projected mean.
                        y = [sum(A[j][i]*(1 if h[j] > 0 else -1)*M[j]
                                 for j in J)//M[i] for i in range(n)]
                        if any(h[i] % 4 == 0 and y[i] % 2 for i in R):
                            continue
                        if any(h[i] % 8 == 0 and y[i] % 2 for i in range(n)):
                            continue
                        b = Fraction(sum(M[i]*y[i]**2 for i in R), size*m)
                        val = Fraction(sum(M[i]*h[i]*y[i] for i in R), 4*m)
                        assert b.denominator == val.denominator == 1
                        assert val % 2 == size*lf % 2
                        key = sig[2]//4, sig[3]//4, int(sig[4]), m, lp, lf, int(b)
                        out[key].add((size, int(val)))
    return out


def carriers():
    out = set()
    for key, entries in intersections(*match()).items():
        _, x, active, m, lp, lf, b = key
        assert lp == 1
        for N in (2, 4):
            for count in range(1, N+1):
                for group in combinations_with_replacement(sorted(entries), count):
                    if sum(s for s, _ in group) != N:
                        continue
                    twice = Fraction(2*sum(v for _, v in group), N)
                    assert twice.denominator == 1
                    for x0 in (x, -x):
                        out.add((8-N, active, m, lf, b, x0, int(twice)))
    print('active parameters', len(out))
    return sorted(out)


def contacts(stream):
    ps = carriers()
    print(len(ps), file=stream)
    for row in ps:
        print(*row, file=stream)
    # On a neutral fifth block through B or C the normalized degree is d/5.
    # All these positions are nonfull at two.
    values = [i for i in range(-3528, 3529) if abs(i) > 2 and 3528 % i == 0]
    for r in (1, 2):
        opts = [i for i in values if i % 5 == r]
        assert len(opts) == 17
        print(*opts, file=stream)
    for H in (4, 36, 252):
        for n, t, w, labels, A in blocks(5):
            for J, (m, r) in enumerate(labels):
                if H % 5 != r and -H % 5 != r:
                    continue
                fixed = H if H % 5 == r else -H
                # A prescribed active tame entry fixes one neutral unknown.
                pivot = -1
                if n <= J < n+t:
                    pivot = max(range(n), key=lambda i: abs(A[J][i]))
                print(H, n, t, w, J, fixed, pivot, file=stream)
                print(*(m for m, r in labels), file=stream)
                print(*(r for m, r in labels), file=stream)
                for row in A:
                    print(*row, file=stream)


if __name__ == '__main__':
    with open('contact.in', 'w') as stream:
        contacts(stream)

