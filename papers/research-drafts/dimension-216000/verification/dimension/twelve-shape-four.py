"""Ordinary m=12, nonuniform shape four. Python 3.8+, integers only."""

from math import isqrt
from collections import Counter


def progression(lo, hi, r, step):
    return range(lo + (r-lo) % step, hi+1, step)


def cost(n, total, residue, step):
    # Least squared norm at fixed sum and common residue.
    if not n:
        assert not total
        return 0
    y = residue + (total - n*residue) // (step*n) * step
    assert (total - n*y) % step == 0
    return n*y*y + (2*y + step)*(total - n*y)


def ps(a, b, c, d, e, f):
    # Symmetric 3x3, rows (a,b,c), (b,d,e), (c,e,f).
    return min(a, d, f, a*d-b*b, a*f-c*c, d*f-e*e,
               a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b) >= 0


def dist(t):
    return (t+160) % 320 - 160


def first(m, n, o):
    M, L = m+1, m+n
    for a in range(-15, 32, 2):
        for j in range(5):
            F = L+8*j
            if (a-8)**2 + 16*(F+o+L//2+1) > 576:
                continue
            for su in range(-m-2*j, m+2*j+1, 2):
                R = a+4*su
                if R % 5 != 1:
                    continue
                for sa in range(-n-2*j, n+2*j+1, 2):
                    Q = 4*sa
                    if Q % 5 != 1 or abs(su)+abs(sa) > L+2*j:
                        continue
                    yield a, R, Q, su+sa, F


def neutral(m, n, o, a, R, Q):
    M = m+1
    for X in progression(-16*M, 32*M, R-4*m, 40):
        xu = cost(m, X-R, -4, 40)
        for Y in progression(-16*n, 32*n, 16*n, 40):
            ya = cost(n, Y, 16, 40)
            for Z in progression(-32*(M+n), 32*(M+n), -4*n, 40):
                if (Z-Q-16*m) % 40:
                    continue
                if (X+Y-2*Z) % 25 or (X+Y+2*Z-32*(M+n)) % 25:
                    continue
                if o == 0 and (X+Z-32*M+10) % 25:
                    continue
                dx = R*R + xu + cost(n, Z, -4, 40)
                dy = Q*Q + ya + cost(m, Z-Q, 16, 40)
                if dx+400*o > 512*M+16*X or dy > 512*n+16*Y:
                    continue
                if not ps(32-a, 32-R, -Q, 32*M-X, -Z, 32*n-Y):
                    continue
                if not ps(16+a, 16+R, Q, 16*M+X, Z, 16*n+Y):
                    continue
                yield X, Y, Z, dx, dy


def doubles(m, n, o, a, R, Q, s, F, X, Y, Z, dx, dy):
    M, L = m+1, m+n
    tx = (X-R+Z+4*L)//40
    ty = (Y-Q+Z-16*L)//40
    for A in progression(-16*M, 16*M, X-16*M, 25):
        U = 16*(16*M+A+X)-dx
        if U < 400*o:
            continue
        for C in progression(-16*n, 16*n, Y-16*n, 25):
            J = 16*(16*n+C+Y)-dy
            if C % 4 or J < 0 or (J < 1600 and Q % 3):
                continue
            t = isqrt(256*M*n)
            for B in progression(-t, t, Z, 25):
                if B % 4:
                    continue
                for q in progression(-16, 15-L//2, A, 4):
                    E = 16*(16+q+a)-a*a-16*F
                    if E < 16*o:
                        continue
                    t = isqrt(256*M)
                    for b in progression(-t, t, 0, 5):
                        if (b-q) % 4:
                            continue
                        r = q*q + cost(m, b-q, 0, 4)
                        if r > 256:
                            continue
                        h = 16*(16+b+R)-a*R+16*s-160*tx
                        if dist(h)**2 > U*E:
                            continue
                        for c in progression(-isqrt(256*n), isqrt(256*n), 1, 5):
                            if c % 4 or r+cost(n, c, 0, 4) > 256:
                                continue
                            k = 16*(c+Q)-a*Q-64*s-160*ty
                            if dist(k)**2 > J*E:
                                continue
                            W = (16-q, 16-b, -c, 16*M-A, -B, 16*n-C)
                            if not ps(*W):
                                continue
                            if not ps(16+q-a, 16+b-R, c-Q,
                                      16*M+A-X, B-Z, 16*n+C-Y):
                                continue
                            if not ps(16+q+2*a, 16+b+2*R, c+2*Q,
                                      16*M+A+2*X, B+2*Z, 16*n+C+2*Y):
                                continue
                            yield W


def active(m, n, W):
    a, _, _, d, e, f = W
    for N in progression(1+(m+n)//2, a, n, 5):
        A, D, F = isqrt(N*a), isqrt(N*d), isqrt(N*f)
        for v in progression(-A, A, 4, 5):
            if (v-N) % 2:
                continue
            for x in progression(-D, D, -13*(d+N), 25):
                if (x-v-4*m) % 10:
                    continue
                for y in progression(-F, F, 13*(f+N), 25):
                    if (y+4*n) % 10 or (x-y+N-e) % 25:
                        continue
                    if v*v+cost(m, x-v, 4, 10)+cost(n, y, -4, 10) > 32*N:
                        continue
                    yield N, y


def degrees(N, y, W):
    f = W[5]
    for g in range(N//4+1):
        h = N-4*g
        for j in progression(-isqrt(g*f), isqrt(g*f), 2*g, 10):
            if j % 4:
                continue
            k = y-2*j
            if (k+4*h) % 10 or (not h and k):
                continue
            if cost(h, k, -4, 10)+cost(g, j, 2, 10) <= f:
                yield h, g, j


def check(o):
    count = [0]*5
    pairs = Counter()
    peak = 0
    for m in range(1, 24):
        for n in progression(1, 23, m+1, 5):
            for T in first(m, n, o):
                count[0] += 1
                for H in neutral(m, n, o, *T[:3]):
                    count[1] += 1
                    for W in doubles(m, n, o, *T, *H):
                        count[2] += 1
                        peak = max(peak, W[0])
                        assert W[0] < 25
                        pairs[m, n] += 1
                        for N, y in active(m, n, W):
                            count[3] += 1
                            for _ in degrees(N, y, W):
                                count[4] += 1
    print(o, count, peak, sorted(pairs.items()))
    assert count[-1] == 0


if __name__ == '__main__':
    check(0)
    check(5)

