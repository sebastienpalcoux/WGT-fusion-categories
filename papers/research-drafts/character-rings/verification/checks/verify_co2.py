"""Ordinary table calculation for the second Conway group.
Run with Python 3.11+ and assertions enabled. The inputs f and the seven
rows are the centralizer orders and ordinary rows 1,2,3,4,5,7,8 of
GAP CTblLib 1.3.11 table Co2, in its own class order. No library required.
The identification of the input data is external to the computation.
"""
from fractions import Fraction as Q
from collections import Counter

f = (
    42305421312000, 743178240, 41287680, 1474560, 466560, 155520, 3096576, 122880, 73728, 49152,
    6144, 6144, 1280, 3000, 600, 5760, 5184, 4320, 3456, 576,
    288, 56, 768, 768, 512, 512, 256, 64, 54, 120,
    60, 40, 11, 864, 288, 288, 288, 96, 96, 48,
    48, 56, 28, 28, 30, 30, 30, 32, 32, 18,
    20, 20, 23, 23, 24, 24, 28, 30, 30, 30,
)
one = (
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
)
X = (
    23, -9, 7, -1, -4, 5, 7, -5, 3, -1,
    3, -1, -1, -2, 3, 4, 0, 3, -3, 1,
    -1, 2, -1, -3, 3, -1, 1, 1, 2, 2,
    1, -1, 1, -2, 0, 1, -3, 2, 1, 0,
    -1, -2, 0, 0, 0, 1, 1, 1, -1, 0,
    0, -1, 0, 0, -1, 0, 0, -2, -1, -1,
)
A = (
    253, 29, 13, -11, 10, 10, 29, 9, 1, 5,
    1, -3, 1, 3, 3, 10, 2, 2, 2, -2,
    -2, 1, -3, 3, 5, 1, -1, -1, 1, 3,
    -1, -1, 0, 2, -2, 2, 4, 2, 0, -2,
    0, 1, -1, -1, 0, 0, 0, 1, -1, -1,
    -1, 1, 0, 0, 0, 0, 1, 2, 0, 0,
)
B = (
    275, 51, 35, 11, 5, 14, 19, 15, 7, -5,
    7, 3, -1, 0, 5, 5, -3, 6, 6, 2,
    2, 2, 3, 5, 3, -1, 1, 1, 2, 0,
    1, 1, 0, 1, 1, -2, 4, 1, 0, 1,
    0, 2, 0, 0, -1, 0, 0, -1, 1, 0,
    0, -1, -1, -1, 0, -1, -2, 1, 0, 0,
)
L = (
    1771, -21, -21, 11, -11, 16, 91, -5, -5, -5,
    -5, 3, -1, -4, 1, 21, -3, -6, 0, 0,
    2, 0, 3, -1, 7, -1, -1, -1, -2, 4,
    -1, 1, 0, 1, 1, 4, -2, 1, -2, 1,
    0, 0, 0, 0, 1, -1, -1, 1, 1, 0,
    0, -1, 0, 0, 0, -1, 0, -1, 1, 1,
)
N = (
    2277, -219, 133, -11, 9, 36, 21, -35, 13, 5,
    13, -3, 1, 2, 7, 1, -3, 6, -12, 4,
    -2, 2, -3, -7, 1, 1, 1, 1, 0, -2,
    1, -1, 0, 3, 1, 0, -2, -1, -2, 1,
    0, -2, 0, 0, 1, -1, -1, -1, -1, 0,
    0, 1, 0, 0, 0, -1, 0, 1, 1, 1,
)
M = (
    4025, -231, 105, 1, -25, 29, 105, -35, 5, 1,
    5, 1, 1, 0, 5, 15, 3, 9, -3, -3,
    1, 0, 1, -5, 5, 1, -1, -1, 2, 0,
    -1, 1, -1, -3, -1, -3, -7, 1, 1, -1,
    1, 0, 0, 0, -1, 0, 0, -1, 1, 0,
    0, 1, 0, 0, 1, 1, 0, -1, 0, 0,
)

rows = (one, X, A, B, L, N, M)
assert all(len(u) == len(f) == 60 for u in rows)
assert all(z == 1 for z in one)
D = f[0]
assert D == 42305421312000 and all(D % z == 0 for z in f)
sizes = [D // z for z in f]
assert sum(sizes) == D
assert [u[0] for u in rows] == [1, 23, 253, 275, 1771, 2277, 4025]


def inner(u, v):
    return Q(sum(i*j*s for i, j, s in zip(u, v, sizes, strict=True)), D)


for i, row in enumerate(rows):
    for j, col in enumerate(rows):
        assert inner(row, col) == (i == j)

for _, x, a, b, l, n, m in zip(*rows, strict=True):
    assert x*x == 1 + a + b
    assert x*a == x + l + m
    assert x*b == x + n + m


def power(j):
    return [x**j for x in X]


assert inner(power(5), A) == inner(power(4), L) == 1
frequencies = Counter()
for z, s in zip(X, sizes, strict=True):
    frequencies[z] += s
assert frequencies == {-9: 56925, -5: 344282400, -4: 90675200,
    -3: 214220160000, -2: 2228701077504, -1: 10284834205800,
    0: 16886352384000, 1: 10180743552000, 2: 2332114329600, 3: 170389185120,
    4: 7344691200, 5: 272025600, 7: 14686650, 23: 1}
assert [inner(power(j), one) for j in range(10)] == [1, 0, 1, 0, 3, 0, 15, 1, 107, 36]

# Scalar check of the rotation-sign comparison at d = 23.
d = X[0]
x2, y2, t2 = Q(d+2, d), Q(d, d+2), Q(4, d*(d+2))
for sigma in (1, -1):
    tau = -(d*t2 - 2*sigma + L[0]*x2 + N[0]*y2) / M[0]
    kappa = 1 + tau
    beta = (Q(1, d) - sigma*t2 + sigma*kappa) / (d-sigma)
    assert (abs(kappa) == abs(beta)) == (sigma == 1)
assert d == L[0]+N[0]-M[0]
print("Co2: character identities, multiplicities, frequencies and scalars verified.")

