"""Small positive or off-sign ternary blocks in the exceptional-pair test.

All ratios are in F_5.  Python 3.9 or newer.  No external libraries.
"""
from itertools import product, combinations_with_replacement
from collections import Counter

alphabet = sorted({(-2)**i * (-5)**j for i in range(6) for j in range(4) if i+j})
weights = (1, 2, 2)
matrix = ((1, 2, 2), (1, 2, -1), (1, -1, 2), (1, -1, -1))


def height(x):
    return (x & -x).bit_length() - 1


def ratio(u, v):
    return u * pow(v, -1, 5) % 5


def multiply(a):
    return tuple(sum(x*y for x, y in zip(row, a)) for row in matrix)


def exception():
    """Possible (P_0,R_0) from I,J; shape 2, then shape 6."""
    yield 2, 2
    for m in (3, 4):
        for rest in combinations_with_replacement(alphabet, m-2):
            for c in alphabet:
                if sum(rest)+8 != (m-3)*c or c % 4 or any(c % v for v in rest):
                    continue
                r = (1-c//4) % 5
                eligible = [v for v in rest if v % 5 and (1-c//v) % 5 == r]
                for bits in product((0, 1), repeat=len(eligible)):
                    p = (1-ratio(4+sum(v*b for v, b in zip(eligible, bits)), 12)) % 5
                    yield p, r


def small(bound=223):
    for a in product(alphabet, repeat=3):
        u, v, w = a
        if v > w or 2*(v+w) % u or (u-w) % (3*v) or (u-v) % (3*w):
            continue
        c = v+w-u
        if c not in alphabet or not 1 <= height(c) <= 4:
            continue
        if not {4, -8}.intersection(a) or max(map(height, a)) > 4:
            continue
        r = ((2*v+2*w-u)//u, (u-w)//v, (u-v)//w)
        for marked in product((0, 1), repeat=3):
            if not any(m and x in (4, -8) for x, m in zip(a, marked)):
                continue
            if any(m and (height(x) > 3 or x == -2 or t % 2 == 0 or
                          height(x) == height(c)) for x, m, t in zip(a, marked, r)):
                continue
            for b in product(*(range(-31, 32, 2) if m else (0,) for m in marked)):
                k = tuple(x*(1 << height(vv)) for x, vv in zip(b, a))
                cost = sum(n*x*x for n, x in zip(weights, k))
                if cost > bound:
                    continue
                y, z, t = k
                residues = {x % 5 for x, m in zip((y, -2*z, -2*t), marked) if m}
                if 0 in residues or len(residues) != 1:
                    continue
                if any(s % (1 << height(x)) for s, x in zip(multiply(k), a+(c,))):
                    continue
                yield cost, a, c, r, marked, k


def contributions(block, P, R):
    cost, a, c, r, marked, k = block
    # mask means five-free AND in U. Signed coordinates throughout.
    for mask in product((0, 1), repeat=3):
        if any(b and (v % 5 == 0 or t % 5 != R) for b, v, t in zip(mask, a, r)):
            continue
        p = multiply(tuple(v*b for v, b in zip(a, mask)))
        if any((x % 5 and not v % 5) or (b and (x-3*v*P) % 5)
               for b, v, x in zip(mask+(0,), a+(c,), p)):
            continue
        vacuum = mixed = overlap = 0
        for n, b, w, z, d, g, t in zip(weights, mask, k, p, a, marked, r):
            if not g or not d % 5:
                continue
            s = ratio(z, 3*d)
            vacuum += n*w*9*d*s
            mixed += n*(9*d)**2*(s*t-b)
            overlap += n*w*9*d*b
        yield ratio(vacuum, 32), mixed % 5, ratio(overlap, 32)


def test(E, T):
    """Record all surviving cost profiles and absolute vacuum entries."""
    for P, R in sorted(E):
        for n in range(4):  # least cost is 64
            for blocks in combinations_with_replacement(T, n):
                costs = sorted(b[0] for b in blocks)
                if sum(costs) > 223:
                    continue
                for vals in product(*(contributions(b, P, R) for b in blocks)):
                    if ((3*P-1)*R-2+sum(k[1] for k in vals)) % 5:
                        continue
                    for lam in (1, 2, 3, 4):
                        for k0 in range(-15, 16, 2):
                            if sum(costs)+k0*k0+800 > 1024:
                                continue
                            v = ratio(k0, 32)
                            if (lam*(v+sum(k[2] for k in vals))-2*R) % 5:
                                continue
                            if (lam*(P*v+sum(k[0] for k in vals))-2) % 5:
                                continue
                            yield P, R, tuple(costs), abs(k0)


if __name__ == '__main__':
    E = set(exception())
    B = list(small(1023))
    print("Extended list through cost 1023, showing one overall sign")
    for b in B:
        if next(x for x in b[-1] if x) > 0:
            print(*b)
    print("Cost counts with both signs", sorted(Counter(b[0] for b in B).items()))
    T = list(small())
    print('Ratios', sorted(E))
    print('Signed blocks, one overall sign shown')
    for b in T:
        if next(x for x in b[-1] if x) > 0:
            print(*b)
    assert min(b[0] for b in T) == 64
    answers = Counter(test(E, T))
    print('Surviving profiles', sorted(answers.items()))
    assert set(answers) == {(4, 2, (128,), 5), (4, 2, (64, 128), 5)}
