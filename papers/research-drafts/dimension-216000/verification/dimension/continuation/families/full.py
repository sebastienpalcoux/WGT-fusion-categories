"""Orbit and transport bounds for a dyadic vector fixed at all odd primes."""
from itertools import combinations, product
from math import isqrt


def admissible(N, start):
    """Filter both primes by the bound for ternary-neutral contacts."""
    def prime(s):
        return all(s % t for t in range(2, isqrt(s) + 1))

    return [s for s in range(start, 12*N + 2)
            if prime(s) and (s <= 2*N or any((s-1) % h == 0 and h*N >= s-1
                                            for h in range(1, 13) if h != 11))]


def low_high(s, t, N, m, tau, r, bound):
    """Attainable low residues at each weight, and one possible high orbit."""
    limit = isqrt(bound)
    low = set()
    high = {(0, 0)}
    for g, i, j in product((1, 2, 4, 8), range(3), range(3)):
        if g >= N:
            continue
        d = g * 3**i * t**j
        for k in range(-limit, limit + 1):
            if k % (2*g) != g:
                continue
            if j and (d - tau*m*k) % N == 0:
                G = g * 3**i
                for h in range(1, bound//(k*k) + 1):
                    if (s-1) % h or (s > 2*G and h*G < s-1):
                        continue
                    low.add((h*k*k, h*d*k % (s*s)))
            if (s*d - tau*m*k) % N == 0:
                for n in range(1, bound//(k*k) + 1):
                    high.add((n*k*k, n*s*d*k % (s*s)))

    residues = [set() for _ in range(bound + 1)]
    residues[0].add(0)
    for i in range(1, bound+1):
        for w, a in low:
            if w <= i:
                residues[i].update((x+a) % (s*s) for x in residues[i-w])
    for i in range(bound+1):
        if any(i+w <= bound and s*w <= r*r + i and
               (r-a) % (s*s) in residues[i] for w, a in high):
            return i
    return None


def run(N, start):
    primes = admissible(N, start)
    counts = [0]*5
    for (p, q), tau in product(combinations(primes, 2), (1, -1)):
        counts[0] += 1
        m = 9*p*p*q*q
        k = pow(tau*m, -1, N)
        r = N - k
        budget = r*(m*k - tau)
        bound = budget // (m - m//p)
        three = ((r*r + 10)//11) * (m - m//9)
        if three > budget:
            continue
        counts[1] += 1
        wp = low_high(p, q, N, m, tau, r, bound)
        if wp is None:
            continue
        counts[2] += 1
        wq = low_high(q, p, N, m, tau, r, bound)
        if wq is None:
            continue
        counts[3] += 1
        if three + (wp + wq)*(m - m//(p*p)) <= budget:
            counts[4] += 1
    print(N, start, len(primes), *counts)
    assert counts[-1] == 0


if __name__ == '__main__':
    print('N lower primes signed three p q cost')
    for choice in ((4, 7), (8, 7), (16, 43)):
        run(*choice)
