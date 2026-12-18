"""Integer check for isolated primes in the A5 case of Perfect.tex.

Run with Python 3.10 or later. Only the standard library is used.
All inequalities and congruences use integers. The placeholder 1 denotes
an omitted denominator, and contributes zero to the recorded rational sum.
"""

from itertools import combinations, combinations_with_replacement, product
from math import isqrt, prod


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def choices(p, count, limit):
    """All multisets at p of the prescribed size, including omissions."""
    levels = [1]
    level = p**3
    while level <= limit:
        levels.append(level)
        level *= p**2
    return combinations_with_replacement(levels, count)


def test(T, size):
    exceptional = T == 28
    primes = [p for p in range(7, T) if prime(p)]
    sets = vectors = rows = small = large = 0
    for S in combinations(primes, size):
        if sum(S) >= T or (exceptional and 7 not in S):
            continue
        sets += 1
        lengths = [30 if exceptional and p == 7 else 60 for p in S]
        costs = [(p - 1) * length // 60 for p, length in zip(S, lengths)]
        reserve = 6 if exceptional else 3
        for counts in product(*(range(1, T // w + 1) for w in costs)):
            U = T - reserve - sum(c * w for c, w in zip(counts, costs))
            if U < 1:
                continue
            vectors += 1
            N = 2 ** (6 * (U + 3))
            limit = 4 * sum(counts) * N
            levels = [choices(p, n, limit) for p, n in zip(S, counts)]
            for data in product(*levels):
                P = prod(multiset[-1] for multiset in data)
                A = P - sum(length * (P // R)
                            for length, multiset in zip(lengths, data)
                            for R in multiset if R != 1)
                if A <= 0:
                    continue
                rows += 1
                # M <= N. Every term is visible and P is the odd part.
                if all(1 not in multiset for multiset in data):
                    power = 2
                    while power * P <= N:
                        if (power * A) % P in (1, P - 1):
                            small += 1
                            print("Congruence survivor", S, data, power)
                            break
                        power *= 2
                # M > N. The floor differs by at most one.
                v = N * A // (20 * P)
                if any(x.bit_count() <= 2 * U for x in (v-1, v, v+1) if x >= 0):
                    large += 1
                    print("Binary survivor", S, data, U, v)
    return T, size, sets, vectors, rows, small, large


if __name__ == "__main__":
    print("T |S| sets vectors tuples pass_i pass_ii")
    expected = [
        (40, 2, 15, 34, 24255, 0, 0),
        (40, 3, 5, 6, 3093, 0, 0),
        (28, 2, 4, 8, 1592, 0, 0),
        (28, 3, 0, 0, 0, 0, 0),
    ]
    for row in expected:
        result = test(*row[:2])
        print(*result)
        if result != row:
            raise SystemExit("Discrepancy in the isolated-prime check")
