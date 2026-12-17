"""Simultaneous signed equations for the small three-packet cases."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd



def exponent_pairs(n, low_a=0, high_b=None):
    """Complete powers modulo 16*27*gcd(2**n-1,3**n-1).

    Keep a<4, b<3 exact. For b>0 the factor of 3 shortens
    the necessary period of 2 modulo 27.
    """
    modulus = 16*27*gcd(2**n-1, 3**n-1)
    assert n % 12 == 0 and 27*(3**n-1) % modulus == 0
    for b in range(n+3 if high_b is None else high_b+1):
        r = n if 16*3**b*(2**n-1) % modulus == 0 else 3*n
        assert 16*3**b*(2**r-1) % modulus == 0
        for a in range(low_a,4+r):
            yield a,b



def shift_candidates(odd, even, L):
    """A small prefilter for x,y,z whose three shifts are present.

    If 2*h = -1-x-y-z and x+h, y+h, z+h are even-list entries, then
    x-y-1, y-x-1, x+y+1 all lie in z+{+/-2*e:e in even} modulo H|L.
    A bit mask records which odd z can give each residue of z+/-2*e.
    """
    H = gcd(L,16*9*5*7*11)
    if H < 10000:
        H = gcd(L,16*9*5*7*13)
    evens = {(s*d)%H for d in even for s in (-2,2)}
    grouped = defaultdict(int)
    entries = sorted(odd)
    for i,z in enumerate(entries):
        grouped[z%H] |= 1<<i
    allow = [0]*H
    for u,mask in grouped.items():
        for e in evens:
            allow[(u+e)%H] |= mask
    def possible(x,y):
        mask = allow[(x-y-1)%H] & allow[(y-x-1)%H] & allow[(x+y+1)%H]
        while mask:
            bit = mask & -mask
            yield entries[bit.bit_length()-1]
            mask -= bit
    return possible


def centered(x, p):
    return (x+p//2) % p-p//2


def k7(d):
    return centered(-d, 7)


def k13(d):
    return centered(-d, 13)


def odd_rows(q):
    # For each signed triple the largest 3-power is at most (1+C)^2.
    C = 35*q
    powers = []
    t = 1
    while t <= (1+C)**2:
        powers.append(t)
        t *= 3
    primes = (3, 5, 7, q)
    divisors = (1, 5, 7, q, 35, 5*q, 7*q, C)
    index = 2 if q == 11 else 1
    signed = set()
    for a, c, sign in product(powers, divisors, (-1, 1)):
        d = a*c*sign
        if sum(d % p == 0 for p in primes) < 2:
            continue
        if abs(centered(d, 5)) > 1 or abs(k7(d)) > 2:
            continue
        if q == 11 and abs(centered(2*d, 11)) not in (0, 2):
            continue
        if q == 13 and abs(k13(d)) > 3:
            continue
        signed.add(d)
    pairs = defaultdict(list)
    for a, b in product(signed, repeat=2):
        c = -1-a-b
        if c in signed and b <= c:
            pairs[a].append((b, c))
    result = []
    for a, pool in pairs.items():
        for three in combinations_with_replacement(sorted(pool), 3):
            row = (a,)+sum(three, ())
            if any(gcd(x, y) == 1 for x, y in combinations(row, 2)):
                continue
            if not any(a % p and all(x % p == 0 for x in row[1:]) for p in primes):
                continue
            if any(sum(x % p != 0 for x in row) == 2 for p in primes):
                continue
            if any(sum(centered(j*x, p)**2 for x in row) > j*(p-j)
                   for p, j in ((5, 1), (7, 1), (q, index))):
                continue
            result.append(row)
    return sorted(result)


def five_seven_extension(y, odd7):
    # H_5 contains y and three even degrees. The remaining members
    # of H_7 are found by indexing the signed residues modulo L.
    L = 16*27*gcd(2**36-1, 3**36-1)
    assert L % (16*27*5*7*13) == 0
    choices = []
    index = defaultdict(list)
    for i, j, c in product(range(1, 40), range(39), (1, 7, 13, 91)):
        d = (2**i*3**j*c) % L
        k = centered(-d, 5)
        if abs(k) != 1 or abs(k7(d)) > 2 or abs(k13(d)) > 3:
            continue
        if gcd(y, d, 3*7*13) < 3:
            continue
        choices.append(d)
        index[k*d % L].append(d)
    extension = defaultdict(list)
    for i, j, c in product(range(1, 40), range(39), (5, 65)):
        d = (2**i*3**j*c) % L
        if abs(k7(d)) <= 2 and abs(k13(d)) <= 3:
            extension[k7(d)*d % L].append(d)
    # At least one of the three even terms omits each factor of y.
    # Choose a factor for which this gives the shortest outer loop.
    p = min((p for p in (3,7,13) if not y%p), key=lambda p: sum(x%p!=0 for x in choices))
    candidates = set()
    for a, b in product([d for d in choices if d%p], choices):
        target = (1-sum(centered(-d, 5)*d for d in (y, a, b))) % L
        for c in index.get(target, ()):
            if c < b:
                continue
            row = (y, a, b, c)
            if gcd(*row, 6*7*13) != 1:
                continue
            if any(gcd(x, z, 12*7*13) < 3 for x, z in combinations(row, 2)):
                continue
            if any(sum(centered(-d, 5)*k(d) for d in row) != -1 for k in (k7, k13)):
                continue
            if sum(k7(d)**2 for d in row) > 6 or sum(k13(d)**2 for d in row) > 12:
                continue
            candidates.add((y,)+tuple(sorted(row[1:])))
    for row in candidates:
        # Exactly one even proper member is common to 5 and 7.
        common = [d for d in row[1:] if k7(d)]
        assert len(common) == 1
        base = tuple(odd7)+tuple(common)
        budget = 6-sum(k7(d)**2 for d in base)
        assert budget in (1, 2)
        residual = (1-sum(k7(d)*d for d in base)) % L
        for left in (extension if budget == 2 else (0,)):
            for x in (extension[left] if budget == 2 else (0,)):
                for z in extension.get((residual-left) % L, ()):
                    new = (x, z) if budget == 2 else (z,)
                    seven = base+new
                    if sum(k7(d)**2 for d in seven) != 6:
                        continue
                    if sum(k7(d)*k13(d) for d in seven) != -1:
                        continue
                    if sum(k13(d)**2 for d in row+new) + 3 > 12:
                        continue
                    if gcd(*seven, 6*5*13) != 1:
                        continue
                    if any(gcd(u, v, 16*27*5*13) < 4 for u, v in combinations(seven, 2)):
                        continue
                    raise AssertionError((row, seven))
    return len(candidates)


def rare_eleven():
    # Three signed odd degrees and three signed even degrees for t=4.
    L = 16*27*gcd(2**60-1, 3**60-1)
    assert L % (16*27*5*7*11) == 0
    C = 35*11
    odd, even = set(), set()
    for c, a, sign in product((1, 5, 7, 11, 35, 55, 77, C), range(63), (-1, 1)):
        x = sign*c*3**a
        if abs(centered(x, 5)) > 1 or abs(k7(x)) > 2:
            continue
        if abs(centered(2*x, 11)) not in (0, 2):
            continue
        count = sum(x % p == 0 for p in (3, 5, 7, 11))
        if 2 <= count <= 3:
            odd.add(x % L)
    for c, (b,a), sign in product((1, 5, 7, 11, 35, 55, 77, C),
                                  exponent_pairs(60,1), (-1, 1)):
        if c != 1 or a:
            x = sign*c*2**b*3**a
            if (abs(centered(x, 5)) <= 1 and abs(k7(x)) <= 2 and
                    abs(centered(2*x, 11)) in (0, 2)):
                even.add(x % L)
    rows = set()
    possible = shift_candidates(odd, even, L)
    for x,y in combinations_with_replacement(sorted(odd),2):
        for z in possible(x,y):
            if z < y:
                continue
            A = (x,y,z)
            if any(gcd(x, y, 3*C) == 1 for x, y in combinations(A, 2)):
                continue
            shift = -(1+sum(A))//2
            for h in (shift, shift+L//2):
                B = tuple((x+h) % L for x in A)
                if not all(x in even for x in B):
                    continue
                if any(gcd(x, y, 3*C) == 1 for x, y in product(A, B)):
                    continue
                if any(sum(centered(j*x, p)**2 for x in A+B) > budget
                       for p, j, budget in ((5, 1, 4), (7, 1, 6), (11, 2, 16))):
                    continue
                rows.add(tuple((x+L//2) % L-L//2 for x in A+B))
    assert rows == {(55, 945, -231, -330, 560, -616),
                    (945, 2079, -55, -540, 594, -1540),
                    (-1485, -385, -21, -540, 560, 924)}
    # The third row has a proper 11-degree exactly 21. The required
    # other degree omitting seven would share at most a factor three.
    for row in sorted(rows):
        if -21 in row:
            continue
        fixed = [x for x in row if x % 5]
        assert len(fixed) == 2
        target = 1-sum(centered(-x, 5)*x for x in fixed)
        choices = defaultdict(list)
        for (a,b),c in product(exponent_pairs(60,1), (1, 7, 11, 77)):
            d = (2**a*3**b*c) % L
            k = centered(-d, 5)
            if abs(k) != 1 or abs(k7(d)) > 2 or abs(centered(2*d, 11)) > 2:
                continue
            if any(gcd(x, d, 12*7*11) < 3 for x in fixed):
                continue
            choices[k*d % L].append(d)
        for s, terms in choices.items():
            for x, y in product(terms, choices.get((target-s) % L, ())):
                five = fixed+[x, y]
                if gcd(*five, 6*7*11) != 1 or gcd(x, y, 12*7*11) < 3:
                    continue
                if any(sum(centered(-u, 5)*centered(-j*u, p) for u in five) != -j
                       for p, j in ((7, 1), (11, 2))):
                    continue
                if any(sum(centered(j*u, p)**2 for u in row+(x, y)) > budget
                       for p, j, budget in ((7, 1, 6), (11, 2, 18))):
                    continue
                if any(abs(centered(2*u, 11)) == 1 for u in (x, y)) and x != y:
                    continue
                raise AssertionError((row, x, y))
    print("Three packets, t=4, q=11   residues 3   survivors 0")


def verify():
    assert not odd_rows(11)
    survivors = []
    rows = odd_rows(13)
    for row in rows:
        five = [abs(x) for x in row if x % 5]
        if len(five) == 3:
            last = abs(1-sum(centered(-x, 5)*x for x in five))
            assert last
            for p in (2, 3, 7, 13):
                while last % p == 0:
                    last //= p
            assert last > 1
        else:
            survivors.append((five, sorted(abs(x) for x in row if x % 7),
                              sorted(abs(x) for x in row if x % 13)))
    assert len(rows) == 8
    assert sorted(survivors) == [([91], [195]*3, [105]*3), ([351], [351], [105]*3)]
    print("Three packets, t=8, q=11,13   odd cases 0,8")
    for five, seven, _ in sorted(survivors):
        count = five_seven_extension(five[0], seven)
        print("  odd five-degree", five[0], "quartets", count, "extensions 0")
    rare_eleven()


if __name__ == "__main__":
    verify()
