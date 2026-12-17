"""Orbit matrices on the vacuum and the intersections at two and three."""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import isqrt


def psd(A):
    if not A:
        return True
    a, *r = A[0]
    if a < 0:
        return False
    B = [x[1:] for x in A[1:]]
    if a == 0:
        return not any(r) and psd(B)
    C = [[a*x-u*v for x, v in zip(y, r)] for y, u in zip(B, r)]
    return psd(C)


def gram(M, w):
    """W times 225 I - (M-10 I)^2 in the orbit sum basis."""
    I = range(len(M))
    H = [[x - (10 if i == j else 0) for j, x in enumerate(row)] for i, row in enumerate(M)]
    return [[w[i] * (225*(i == j) - sum(H[i][r]*H[r][j] for r in I))
             for j in I] for i in I]


def patterns():
    for m in (1, 3):
        A = [21, 126, -84] if m == 1 else [63, -42, -252]
        B = [-14, 56] if m == 1 else [28, -112]
        for a in range(1, 4):
            for b in range(1, 5-a):
                for F in combinations_with_replacement([(d, t) for d in A for t in (1, 2)], a):
                    if sum(t for d, t in F) > 3 or not any(d % 2 for d, t in F):
                        continue
                    choices = [(d, t) for d in B for t in (1, 2) if d != -14 or t == 2]
                    for G in combinations_with_replacement(choices, b):
                        if sum(t for d, t in F+G) <= 4:
                            yield m, F, G


def local_part(d, p):
    x = 1
    while d % (p*x) == 0:
        x *= p
    return x


def matrices(m, F, G):
    d = [1] + [x for x, t in F+G]
    w = [1] + [t for x, t in F+G]
    n = len(w)
    A = list(range(1+len(F)))
    B = [0] + list(range(1+len(F), n))
    q2 = [local_part(x, 2) for x in d]
    q3 = [local_part(x, 3) for x in d]

    def rec(i, M):
        if i == n:
            if len(B) == 2 and (M[B[1]][B[1]]-l) % 7:
                return
            # Transport at three.
            y = sum(M[0][j]*d[j] for j in B)
            for h in range(n):
                z = sum(M[h][j]*d[j] for j in B)
                if h in B:
                    if (z-y*d[h]) % (3*q3[h]):
                        return
                elif z % q3[h]:
                    return
            yield M, gram(M, w)
            return
        options = []
        for j in range(1, i):
            bound = isqrt(176*w[j]//w[i])
            options.append([x for x in range(-bound, bound+1)
                            if (x-7*s*m*w[j]) % 5 == 0 and x*w[i] % w[j] == 0])
        diagonals = [b for b in range(-5, 26) if (b-7*s*m*w[i]) % 5 == 0]
        if i == n-1 and len(B) == 2:
            diagonals = [b for b in diagonals if (b-l) % 7 == 0]
        cap = 225 - (l-10)**2 - 49*sum(w[1:i+1])
        for off in product(*options):
            row = (7*s,) + off
            if i in B and sum(row[j]*d[j] for j in A) % q2[i]:
                continue
            left = 225 - sum(w[i]*x*x//w[j] for j, x in enumerate(row))
            if left < 0:
                continue
            for b in diagonals:
                c = left - (b-10)**2
                if c < 0 or 49*w[i]*(l + sum(off) + b - 20)**2 > cap*c:
                    continue
                W = [M[j] + [row[j]*w[i]//w[j]] for j in range(i)] + [list(row) + [b]]
                if i == len(F):
                    # Transport on A once its principal submatrix is known.
                    y = sum(W[0][j]*d[j] for j in A)
                    if any((sum(W[h][j]*d[j] for j in A)-y*d[h]) % (2*q2[h]) for h in A):
                        continue
                if psd(gram(W, w)):
                    yield from rec(i+1, W)

    for s in (-1, 1):
        for l in range(-4, 25):
            if (l*m-7*s) % 5 or (l-10)**2+49*sum(w[1:]) > 225:
                continue
            yield from rec(1, [[l]])


def outside(M, G, wgt):
    # Couplings of a position of degree D outside seven-divisible degrees,
    # using a fifth orbit length of at least two.
    ranges = [range(-isqrt(G[i][i]//2), isqrt(G[i][i]//2)+1) for i in range(3)]
    for D in (12, 24, 48):
        for v in product(*ranges):
            k, a, b = v
            if (k-M[0][0]*D) % 5 or (a-wgt*k) % 5 or (b-2*k) % 5:
                continue
            if (k+21*a) % (D//3) or (k-14*b) % 3:
                continue
            if psd([[G[i][j]-2*v[i]*v[j] for j in range(3)] for i in range(3)]):
                yield D, v


if __name__ == "__main__":
    counts = Counter()
    for m, F, G in patterns():
        for M, R in matrices(m, F, G):
            counts[F, G] += 1
            if m == 1:
                wgt = F[0][1]
                assert not list(outside(M, R, wgt))
            else:
                # The two entries joining degree 63 to the two degrees 28.
                assert abs(M[0][1]) == 7 and M[0][1] == 7*M[1][3] == 7*M[1][4]
    for key, n in counts.items():
        print(key, n)

