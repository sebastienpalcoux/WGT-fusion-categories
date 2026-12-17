#!/usr/bin/env python3
"""Short ternary invariants at a neutral dyadic label of degree 18.

Uses only integer arithmetic and the Python standard library.
The row format is (coefficient x, orbit length m, signed vacuum entry b,
signed degree d). The sign on each orbit makes its coefficient positive.
"""
from functools import lru_cache

def valuation(x, p):
    n = 0
    while x % p == 0:
        x //= p
        n += 1
    return n

def choices(A, N):
    for h in (0, 1):
        for a in (0, 1, 2):
            if h == a == 0:
                continue
            for j in (1, 2, 3):
                d = 2**a * 3**h * 5**j
                for x in (1, 2):
                    for m in range(1, N // (x*x) + 1):
                        if m == 7 or (d == 15 and m % 4):
                            continue
                        if (x-d) % 2 and (m % 2 or j == 3):
                            continue
                        for b in range(-18, 19):
                            if b % 9 == 0 or (b % 3 == 0) != bool(h):
                                continue
                            if m*b*b > 324 - (A-9)**2:
                                continue
                            signed = d if (d - A*b) % (3**(1+h)) == 0 else -d
                            yield x, m, b, signed

@lru_cache(None)
def traces(d, m):
    """Possible traces of S/lcm on a full orbit before a change of signs."""
    g = d // 5**valuation(d, 5)
    if d % 2 and (m == 1 or d == 15):
        return (0,)
    return tuple(t for t in range(1-m*g, m*g)
                 if (t-m*g) % 3 == 0
                 and not (d % 3 and m == 2 and t % 2))

def passes(N, seq, remaining, degree_sum):
    if degree_sum % 27:
        return False
    if N == 7 and all((degree_sum - 216*s) % 1152 for s in (-1, 1)):
        return False
    if N == 6 and all((degree_sum + L - 216*s) % 1152
                      for s in (-1, 1) for L in (-675, -135, 135, 675)):
        return False
    # A contributing odd orbit outside the support costs at least 36.
    if remaining < 36 and not any(d % 2 and m > 1 and abs(d) != 15
                                  for x, m, b, d in seq):
        return False
    totals = {5}
    for x, m, b, d in seq:
        weight = (x if d > 0 else -x) * 5**valuation(d, 5)
        totals = {s + weight*t for s in totals for t in traces(abs(d), m)}
    return 0 in totals

def profiles(A, N):
    rows = sorted(choices(A, N))
    def extend(start, cost, room, target, degree_sum, seq):
        if target*target > cost*room:
            return
        if not cost:
            if passes(N, seq, room, degree_sum):
                yield tuple(seq)
            return
        for j in range(start, len(rows)):
            x, m, b, d = rows[j]
            u = cost - m*x*x
            v = room - m*b*b
            w = target - m*x*b
            if u < 0 or v < 0 or w*w > u*v:
                continue
            yield from extend(j, u, v, w, degree_sum + m*x*d, seq + [rows[j]])
    yield from extend(0, N, 324 - (A-9)**2, 5*(27-A), 5, [])

def main():
    count = 0
    for A in range(20, 27):
        if A % 3 == 0:
            continue
        for N in range(1, 8):
            if (A+9)*(25+N) < 900:
                continue
            for seq in profiles(A, N):
                print(A, N, seq)
                count += 1
                shape = tuple((x, m, b, d % 2) for x, m, b, d in seq)
                assert (A, shape) in [
                    (23, ((1, 1, 6, 1), (1, 2, 3, 0), (1, 2, 4, 0))),
                    (25, ((1, 2, 2, 0), (1, 2, 3, 0)))]
    print("Total profiles", count)
    assert count == 5

if __name__ == "__main__":
    main()

