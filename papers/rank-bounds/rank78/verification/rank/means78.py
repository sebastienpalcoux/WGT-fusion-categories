"""The signed mean tests on exact powers at isolated p^3."""
from itertools import product


cases = (
    (5, 7, 11, ((47, 13), (84, 14), (177, 23), (214, 24),
                (7, 33), (12, 68))),
    (5, 7, 13, ((62, 2), (26, 50), (38, 134))),
    (7, 5, 17, ((30, 6), (82, 14))),
)


def exclusion(x):
    if not x.exact or x.m != 4:
        return None
    for p, q, r, exponents in cases:
        if set(x.S) == {2, 3, p, q, r} and x.sparse == {p} and x.J == {q: 1, r: 1}:
            if x.low[x.S.index(p)] == 3 and tuple(x.low[:2]) in exponents:
                return "means78"
    return None


def centered(x, p):
    return (x + p//2) % p - p//2


def trial(p, q, r, a, b):
    P = p**3
    M = 2**a * 3**b * P * q * r
    (_sign, c), = [
        (s, c) for s in (-1, 1) for c in range(1, p)
        if not ((M//q + s) % q or (M//r + s) % r
                or (M//P*c + s) % P)
    ]
    budget = c*(p+1)*p*p - c*c
    assert 4*budget < P**2 and a >= 6

    def letters(evens):
        out = set()
        powers = range(1, a-1) if evens else [0]
        for u, v, w, i, j in product(powers, range(b+1), (0, 1, 3),
                                     range(2), range(2)):
            if sum(bool(z) for z in (u, v, w, i, j)) < 2:
                continue
            d = 2**u * 3**v * p**w * q**i * r**j
            if d > 2*(M >> a):
                continue
            h = centered(c*d, P)
            if h*h > budget or h == c*d:
                continue
            if centered(d, q)**2 > q-3 or centered(d, r)**2 > r-3:
                continue
            if i == 0 and d**(q-1) <= q**(q-3)*M:
                continue
            if j == 0 and d**(r-1) <= r**(r-3)*M:
                continue
            out.update((d, -d))
        return out

    odd = letters(False)
    even = letters(True)
    assert all(-1-x-y not in odd for x, y in product(odd, repeat=2))
    hits = 0
    for x, d in product(odd, even):
        e = -1-x-d
        if e < d or e not in even:
            continue
        hits += 1
        assert all(e-d-y not in odd for y in odd)
    print((p, q, r, a, b), c, len(odd), len(even), hits, 0)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for p, q, r, exponents in cases:
        for a, b in exponents:
            trial(p, q, r, a, b)


if __name__ == "__main__":
    verify()
