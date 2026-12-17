"""Supplementary local packet tests for the square-dimensional case."""
from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod

from pairs import centered, exponent_pairs


def sparse_powers():
    primes = (11, 13, 17, 19, 23, 29, 31)
    for p in primes:
        L = 144*gcd(2**180-1, 3**180-1, p**180-1)
        left = {(35*pow(p, s, L)+sign) % L
                for s in range(1, 180, 2) for sign in (-1, 1)}
        left = {d for d in left if d % 144 == 0}
        if left:
            powers = {pow(2, i, L)*pow(3, j, L) % L
                      for i in range(4, 184) for j in range(2, 182)}
            for c in range(1, 71):
                if gcd(c, 210*p) == 1:
                    assert not left.intersection((c*x) % L for x in powers)
    print("Sparse prime test  ", primes, "  survivors 0")


def period(P):
    return 16*27*gcd(2**P-1, 3**P-1)


def legitimate(a, b, c, primes, indices):
    # Candidate of absolute degree 2**a 3**b c, with c a divisor
    # of the product of the packet primes. All tested labels are
    # Galois fixed members of P_2 outside the fours and the vacuum.
    factors = [p for p in primes if c % p == 0]
    # In a doubled-seven test the coefficient restriction at seven
    # can be separate, while seven may divide the degree.
    extra = c // prod(factors)
    assert extra in (1, 7)
    if extra == 7:
        factors.append(7)
    if a:
        factors.append(2**a)
    if b:
        factors.append(3**b)
    if len(factors) < 2:
        return False
    d = 2**a*3**b*c
    for p, j in zip(primes, indices):
        if d % p:
            k = centered(j*d, p)
            if k % j or k*k > j*(p-j) or (p == 5 and abs(k) > 1):
                return False
            # Compare to a proper position of H_p omitting each factor.
            if 2*d <= p*max(factors):
                return False
    return True


def no_odd_solution(primes, indices):
    C = prod(primes)
    divisors = [c for c in range(1, C+1) if C % c == 0]
    odd = set()
    b = 0
    while 3**b <= (1+C)**2:
        for c in divisors:
            if legitimate(0, b, c, primes, indices):
                d = 3**b*c
                odd.update((d, -d))
        b += 1
    for a, b in combinations_with_replacement(odd, 2):
        c = -1-a-b
        if c in odd and min(gcd(a,b), gcd(a,c), gcd(b,c)) > 1:
            raise AssertionError((primes, indices, a, b, c))


def no_rare_solution(primes, indices, P):
    L = period(P)
    C = prod(primes)
    assert L % (16*27*C) == 0 and max(primes) < 32
    divisors = [c for c in range(1, C+1) if C % c == 0]
    odd, even = set(), set()
    for (a,b),c in product(exponent_pairs(P), divisors):
        if b and c == C:
            continue
        if legitimate(a, b, c, primes, indices):
            d = 2**a*3**b*c
            (even if a else odd).update((d % L, -d % L))
    # For index one, the signed sum in H_p is odd. Some odd degree
    # omits p. The last packet prime cannot be omitted with the first.
    p, q = primes[0], primes[-1]
    assert indices[0] == indices[-1] == 1
    first = [x for x in odd if x % p]
    second = [x for x in odd if x % q]
    assert not set(first).intersection(second)
    third = [x for x in odd if x % p == 0] # odd five-/seven-omissions
    if len(primes) == 2:
        third = [x for x in third if x % 3]
    # Index the parity of all contributions to the packet sums.
    parity = {d: sum((centered(j*d,t) % 2) << i
                     for i,(t,j) in enumerate(zip(primes, indices)))
              for d in odd}
    goal = sum((j % 2) << i for i,j in enumerate(indices))
    by_parity = defaultdict(list)
    for c in third:
        by_parity[parity[c]].append(c)
    for a, b in product(first, second):
        if gcd(a,b,3*C) == 1:
            continue
        for c in by_parity[goal ^ parity[a] ^ parity[b]]:
            h = -(1+a+b+c)//2
            for shift in (h, h+L//2):
                e = (a+shift) % L
                if e not in even:
                    continue
                A = (a,b,c)
                B = (e,(b+shift) % L,(c+shift) % L)
                if B[1] not in even or B[2] not in even:
                    continue
                if any(gcd(x,y,3*C) == 1 for x,y in combinations(A,2)):
                    continue
                if any(gcd(x,y,3*C) == 1 for x,y in product(A,B)):
                    continue
                if any(sum(centered(j*x,t)**2 for x in A+B) > j*(t-j)
                       for t,j in zip(primes,indices)):
                    continue
                raise AssertionError((primes, indices, A, B))


def signed_triples():
    for primes, indices, P in (
            ((7,11), (1,1), 60), ((7,13), (1,1), 36),
            ((5,7,17), (1,1,1), 48), ((5,7,17), (1,2,1), 48),
            ((5,7,19), (1,1,1), 36)):
        no_odd_solution(primes, indices)
        no_rare_solution(primes, indices, P)
        print("Packets", primes, "indices", indices, "  t=4,8   survivors 0")




def lift_quartets(rows,q,n):
    """Filter each congruence again at exponent period 6*n.

    For fixed old residues reconstruct *all* representatives on the
    larger grid. Exponent 4 needs both its exact and periodic lifts.
    """
    L = period(n)
    t = 6*n
    M = 2*period(t)
    assert M % L == 0 and L % 5 == 0
    assert 32*(2**t-1) % M == 0 and 27*(3**t-1) % M == 0
    needed = {x for row in rows for x in row}
    lifts = defaultdict(set)
    for (a,b),c in product(exponent_pairs(n),(1,7,q,7*q)):
        x = 2**a*3**b*c % L
        if x not in needed:
            continue
        r = n if 16*3**b*(2**n-1) % L == 0 else 3*n
        A = [a] if a < 4 else range(a,t+5,r)
        B = [b] if b < 3 else range(b,t+3,n)
        for u,v in product(A,B):
            d = 2**u*3**v*c % M
            assert d % L == x
            lifts[x].add(centered(-x,5)*d % M)
    assert set(lifts) == needed
    result = []
    for row in rows:
        A,B,C,D = (lifts[x] for x in row)
        AB = {(a+b)%M for a in A for b in B}
        if any((1-c-d)%M in AB for c in C for d in D):
            result.append(row)
    return result


@cache
def five_quartets(q=13,j=1,P=36):
    L = period(P)
    assert L % (16*27*5*7*q) == 0
    odd, even = set(), set()
    for (a,b),c in product(exponent_pairs(P), (1, 7, q, 7*q)):
        if (a != 0)+(b != 0)+(c % 7 == 0)+(c % q == 0) < 2:
            continue
        d = (2**a*3**b*c) % L
        if abs(centered(d, 5)) != 1:
            continue
        if abs(centered(d, 7)) > 2 or abs(centered(j*d, q)) > ((4 if q == 19 else 3) if j == 1 else 2):
            continue
        if q == 11 and a == 0 and b == 1 and c == 7:
            continue  # the eleven-degree 21
        (even if a else odd).add(d)

    def term(d):
        return centered(-d, 5)*d

    mixed = defaultdict(list)
    for x, y in product(odd, even):
        if gcd(x, y, 3*7*q) >= 3:
            mixed[(1-term(x)-term(y)) % L].append((x, y))
    quartets = set()
    for equal_parity in (odd, even):
        same = sorted((term(d),d) for d in equal_parity)
        if equal_parity is even and not any(term(x)%3 == 1 for x in odd):
            # With only one odd term, it cannot give the full sum modulo three.
            # Choose an even term omitting three as the first same-parity entry.
            pairs = product([A for A in same if A[1]%3], same)
        else:
            pairs = combinations_with_replacement(same,2)
        for (u,z), (v,w) in pairs:
            for x, y in mixed.get((u+v) % L, ()):
                row = tuple(sorted((x,y,z,w)))
                if any(sum(centered(d,5)*centered(t*d,p) for d in row) != -t
                       for p,t in ((7,1),(q,j))):
                    continue
                if gcd(*row, 6*7*q) != 1:
                    continue
                if any(gcd(r, s, 12*7*q) < 3 for r,s in combinations(row, 2)):
                    continue
                if any(sum(centered(t*d,p)**2 for d in row) > t*(p-t) for p,t in ((7,1),(q,j))):
                    continue
                if j == 2:
                    moved = [d for d in row if abs(centered(2*d,q)) == 1]
                    if len(moved) not in (0,2) or len(set(moved)) > 1:
                        continue
                quartets.add(row)
    if P in (48,60):
        assert len(quartets) == (466 if q==17 else 35)
        return lift_quartets(sorted(quartets),q,P)
    return sorted(quartets)


def seven_extension(row,q=13,j=1,P=36):
    L = period(P)
    base = [d for d in row if d % 7]
    budget = 6-sum(centered(d, 7)**2 for d in base)
    assert budget in (1, 5)
    target = 1-sum(d*centered(-d, 7) for d in base)
    goal = -j-sum(centered(d,7)*centered(j*d,q) for d in base)
    cap = j*(q-j)-sum(centered(j*d,q)**2 for d in row)
    ones, twos = defaultdict(list), []
    for (a,b),c in product(exponent_pairs(P), (5, 5*q)):
        if a == b == 0 and c == 5:
            continue
        d = (2**a*3**b*c) % L
        if abs(centered(j*d,q)) > ((4 if q == 19 else 3) if j == 1 else 2):
            continue
        if any(gcd(x,d,16*27*5*q) < 4 for x in base):
            continue
        k = centered(-d, 7)
        if abs(k) == 1:
            ones[k*d % L].append(d)
        if abs(k) == 2:
            twos.append(d)
    for d in (twos if budget == 5 else [0]):
        for e in ones.get((target-d*centered(-d,7)) % L, ()):
            rest = [d,e] if d else [e]
            if gcd(*(base+rest),6*5*q) != 1:
                continue
            if d and gcd(d,e,16*27*5*q) < 4:
                continue
            if sum(centered(x,7)*centered(j*x,q) for x in rest) != goal:
                continue
            if sum(centered(j*x,q)**2 for x in rest) > cap:
                continue
            raise AssertionError((row, rest))


def packet_union():
    quartets = five_quartets()
    assert len(quartets) == 24
    for row in quartets:
        assert len(set(row)) == 4
        assert sum(d % 2 for d in row) == 1
        seven_extension(row)
    print("Packets 5,7,13   quartets 24   three-position extensions 0")
    quartets = five_quartets(11,2,60)
    assert len(quartets) == 11
    for row in quartets:
        assert sum(d % 2 for d in row) == 1
        assert sum(d % 7 != 0 for d in row) == 1
        seven_extension(row,11,2,60)
    print("Packets 5,7,11   quartets 11   three-position extensions 0")


def verify():
    sparse_powers()
    signed_triples()
    packet_union()


if __name__ == '__main__':
    verify()

