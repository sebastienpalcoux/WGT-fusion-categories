"""Two simple packets on support 2,3,7,q with q=11 or 13."""
from collections import defaultdict
from itertools import combinations_with_replacement, product
from more import period
from pairs import centered, exponent_pairs


def small_seven(q, n):
    L = period(n)
    assert L % (16*27*7*q) == 0
    shared = set()
    for a, b in exponent_pairs(n, 2):
        if b < 2:
            continue
        d = 2**a * 3**b
        if centered(-d, 7)*centered(-d, q) == -1:
            shared.add(d % L)
    for j, u in product([i for i, _ in exponent_pairs(n, 2, 0)], range(2, n+3)):
        A, B = q*3**u, q*2**j
        x, y = centered(-A, 7), centered(-B, 7)
        if abs(x) != 1 or abs(y) != 2:
            continue
        for s in (-1, 1):
            d = s*(1-x*A-y*B) % L
            assert (d+s) % 7 or d not in shared
    return len(shared)


def four_odd(q, n):
    L = period(n)
    assert L % (16*27*7*q) == 0
    K = 7*q

    def choices(a, b, c):
        if not b and c != K:
            return
        d = 2**a * 3**b * c
        x, y = centered(-d, 7), centered(-d, q)
        if abs(x) > 2 or abs(y) > 3:
            return
        if (x and 2*d <= 7*c) or (y and 2*d <= q*c):
            return
        for s in (-1, 1):
            yield (s*d % L, s*x, s*y, s, a, b, c)

    odd = [t for c in (7, q, K) for b in range(n+3) for t in choices(0, b, c)]
    even = defaultdict(list)
    for c in (7, q, K):
        for a, b in exponent_pairs(n, 1):
            for t in choices(a, b, c):
                d, x, y = t[:3]
                even[2*d % L, 2*x, 2*y].append(t)

    for A, B, C in combinations_with_replacement(odd, 3):
        if A != B and B != C and abs(1+A[3]+B[3]+C[3]) != 2:
            continue
        key = (-(1+A[0]+B[0]+C[0])) % L, 1-A[1]-B[1]-C[1], 1-A[2]-B[2]-C[2]
        for E in even.get(key, ()):
            assert any(sum(x[i]**2 for x in (A, B, C, E)) > p-1
                       for i, p in ((1, 7), (2, q)))
    return len(odd), len(even)


def verify():
    for q in (11, 13):
        counts = (small_seven(q, 60), *four_odd(q, 60))
        print("Two fours with ordinary packets 7,", q, counts, "survivors 0")
        assert counts == {11: (126, 282, 17788), 13: (100, 250, 17018)}[q]


if __name__ == "__main__":
    verify()
