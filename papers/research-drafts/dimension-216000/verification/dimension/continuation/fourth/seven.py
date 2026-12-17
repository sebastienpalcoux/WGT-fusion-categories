"""Use the same determinant tests at seven for the indicated denominators."""
from five import matrices, high_coefficients, inverse_at
from itertools import product
import sys

if not __debug__:
    raise RuntimeError("Run without -O so all checks are enabled")


def active_bound(C, K):
    M = [[C[i][j] for j in K] for i in K]
    signs, values = set(), []
    for h in product((-1, 1), repeat=len(K)-1):
        sign, J = inverse_at(M, h)
        assert sign
        signs.add(sign)
        z = [row[0] for row in J]
        values.append([sum(C[i][j]*x for j, x in zip(K, z)) for i in range(1, len(C))])
    assert len(signs) == 1
    return any(max(map(abs, row)) < 6 for row in zip(*values))


for filename, high, allowed in zip(sys.argv[1:], (True, False), ({2, 3, 6}, {3})):
    count = supports = 0
    for C in matrices(filename, high, 7, allowed):
        count += 1
        for mask in range(1, 1 << (len(C)-high), 2):
            K = [i for i in range(len(C)-high) if mask >> i & 1]
            supports += 1
            if high:
                assert not high_coefficients(C, K)
            else:
                assert active_bound(C, K)
    print('neutral' if high else 'active', 'matrices', count, 'supports', supports)
