"""Prime bound at the 176400 core. Requires both.py."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, lcm
from both import prime, orbits, psd, restricted, DEGREES

if not __debug__:
    raise RuntimeError('Enable assertions.')


def disjoint(p, t, counts):
    L = t*(t+1)
    if t == 7:
        divisors, top = [(200, 8), (400, 16)], 400
    else:
        divisors = [(x*y*z, min(x*y, x*z, y*z))
                    for x, y, z in product((1, 2, 4, 8, 16), (1, 3, 9), (1, 7, 49))]
        top = 7056
    for a in range(1, L):
        if a % t == 0:
            continue
        types = []
        for d, g in divisors:
            for n in range(2, L):
                if (p-1) % n or n*g < p-1:
                    continue
                for u in range(1, (L-1)//n+1):
                    if (u-a*d*d) % t:
                        continue
                    limit = isqrt(min(a*u, u*(L-u*n), a*(L-a)//n, (L-a)*(L-u*n)//n))
                    for k in range(-limit, limit+1):
                        if (k-a*d) % t:
                            continue
                        if k*k == a*u and ((a*d-k) % (t*t) or top*k % (a*d)):
                            continue
                        types.append((d,n,u,k))

        def together(i, j):
            d,n,u,k = types[i]
            e,m,v,h = types[j]
            limit = isqrt(min(u*v, (L-u*n)*(L-v*m)//(n*m)))
            for x in range(-limit, limit+1):
                if (x-a*d*e) % t:
                    continue
                if (a*u-k*k)*(a*v-h*h) < (a*x-k*h)**2:
                    continue
                if ((L-a)*(L-u*n)-n*k*k)*((L-a)*(L-v*m)-m*h*h) < n*m*((L-a)*x+k*h)**2:
                    continue
                if u*v == x*x and (u*e-x*d) % (t*t):
                    continue
                return True
            return False

        choices = [[j for j in range(i,len(types)) if together(i,j)]
                   for i in range(len(types))]

        def search(I, indices, room, N):
            if I:
                counts['lists'] += 1
                if (a+sum(d*n*k for d,n,u,k in I)) % p == 0:
                    counts['vacuum'] += 1
                    assert not equations(I, a, t, L, p), (p,t,a,I)
            for j in indices:
                d,n,u,k = types[j]
                if n*k*k > room:
                    continue
                J = I+[types[j]]
                if any(h*h+N+n+m*(v*v-1) > L*v for e,m,v,h in J):
                    continue
                search(J, [i for i in indices if i in choices[j]], room-n*k*k, N+n)
        search([], list(range(len(types))), a*(L-a), 0)


def equations(I, a, t, L, p):
    for i,(d,n,u,k) in enumerate(I):
        S = {(k+d*n*u, L*u-k*k-n*u*u)}
        for e,m,v,h in I[:i]+I[i+1:]:
            T = set()
            for residue,room in S:
                limit = isqrt(room//m)
                for x in range(-limit, limit+1):
                    if (x-a*d*e) % t == 0:
                        T.add((residue+x*m*e, room-m*x*x))
            S = T
        if not any(w % p == 0 for w,r in S):
            return False
    return True
def rows(p, I, a, T):
    M = [1] + [m for m, d, k in I]
    n = len(M)
    U = [[36 * M[i] * (i == j) - sum((m * o[i] * o[j] for o, m in zip(T, M))) for j in range(n)] for i in range(n)]
    for k in (1, 2, 4, 5):
        for s in range(1, U[0][0] // (k * k) + 1):
            X = []
            for i, (m, d, j) in enumerate(I, 1):
                b = isqrt(U[i][i] // s)
                X.append(tuple((x for x in range(-b, b + 1) if s * x % m == 0 and (x - k * d * m) % 3 == 0 and ((x * s // m - k * d * s) % 3 == 0))))
            for z in product(*X):
                if (k + sum((x * d for x, (m, d, j) in zip(z, I)))) % p:
                    continue
                v = (k,) + z
                C = [[U[i][j] - s * v[i] * v[j] for j in range(n)] for i in range(n)]
                if psd(C):
                    yield (s, v, C)


def test(p, c):
    for I in orbits(p):
        N = F = 0
        for m, d, k in I:
            L = [m // n for n in range(1, 13) if (p - 1) % n == 0 and m % n == 0 and (n * dict(DEGREES)[d] >= p - 1) and (m // n in (1, 2, 3, 6))]
            if not L:
                break
            N += m
            F += m * (max(L) == 1)
        else:
            t = 1 if all((k % 2 == 0 for m, d, k in I)) else 2
            if N + F + 2 + t > 42:
                continue
            room = 36 - sum((m * k * k for m, d, k in I)) - t
            for a in (1, -2, 4, -5):
                if a * a > room:
                    continue
                for T in restricted(p, I, a):
                    c['T'] += 1
                    Y = list(rows(p, I, a, T))
                    if not Y:
                        continue
                    if t == 2 and (not any((psd([[C[i][j] - s * x * y for j, y in enumerate(v)] for i, x in enumerate(v)]) for s, v, _ in Y for h, w, C in Y))):
                        continue
                    m = sum((r for r, d, k in I))
                    assert p == 463 and m in (12, 21) and all((d == 19600 and k == 1 for r, d, k in I))
                    assert m == 12 and a in (1, -2) or (m == 21 and a == 1)
                    assert all((sum(r[1:]) == a - 1 if m == 12 else sum(r[1:]) == -3 for r in T[1:]))
                    c[m, a] += 1


def options():
    S = [(s, k) for s in range(1, 21) for k in [1, 2, 4] if s * k * k <= 20 and s * k % 4 == 0 and any((s % n == 0 and 462 % n == 0 and (s // n in (1, 2, 3, 6, 9, 18)) for n in range(1, 13)))]

    def rec(X, i, B):
        if len(X) >= 2:
            yield X
        for j in range(i, len(S)):
            s, k = S[j]
            if B >= s * k * k:
                yield from rec(X + [S[j]], j, B - s * k * k)
    yield from rec([], 0, 20)


def row_options(S, i, j):
    m, k = S[i]
    n, h = S[j]
    step = n // gcd(m, n)
    lim = isqrt((36 * m - m * m * k * k * 7 // 4) * n // (m * m))
    for y in range(-lim, lim + 1):
        if y % step or (y - n * k * h) % 3 or (y * m // n - m * k * h) % 3:
            continue
        yield y


def matmul(A, B):
    return [[sum((x * y for x, y in zip(r, c))) for c in zip(*B)] for r in A]


def matrices(S):
    M = [1, 12] + [s for s, k in S]
    N = len(M)
    Z = lcm(*M)

    def rec(T):
        i = len(T)
        if i == N:
            R = matmul(T, T)
            for j in range(N):
                R[j][j] -= 36
            if matmul(T, R) == [[3 * u for u in row] for row in R]:
                yield T
            return
        lead = [t[i] * M[j] // M[i] for j, t in enumerate(T)]
        for L in product(*(row_options(S, i - 2, j - 2) for j in range(i, N))):
            W = T + [lead + list(L)]
            n = len(W)
            if psd([[36 * (Z // M[j]) * (j == h) - sum((r * s * (Z // b) for r, s, b in zip(u, v, M))) for h, v in enumerate(W)] for j, u in enumerate(W)]):
                yield from rec(W)
    yield from rec([[-2, 12] + [m * k for m, k in S], [1, -3] + [m * k // 4 for m, k in S]])


def det(A):
    if not A:
        return 1
    n = len(A)
    sgn = 1
    last = 1
    for i in range(n):
        if not A[i][i]:
            j = next((j for j in range(i + 1, n) if A[j][i]), None)
            if j is None:
                return 0
            A[i], A[j] = (A[j], A[i])
            sgn = -sgn
        p = A[i][i]
        for j in range(i + 1, n):
            for r in range(i + 1, n):
                A[j][r] = (A[j][r] * p - A[i][r] * A[j][i]) // last
        last = p
    return sgn * last


def span(M, k, Z):
    n = len(k)
    rows = [[Q(x) for x in M[i]] + [Q(k[i])] for i in Z]
    v = [Q(i not in Z) for i in range(n)] + [Q(1)]
    for j in range(n+1):
        a = next((s for s in rows if s[j]),None)
        if a is None:
            continue
        rows.remove(a)
        v = [x-y*v[j]/a[j] for x,y in zip(v,a)]
        rows = [[x-y*r[j]/a[j] for x,y in zip(r,a)] for r in rows]
    return not any(v)


def endpoint(S, T, counts):
    n = len(S)
    k = [x for m,x in S]
    v = [m*x//2 for m,x in S]
    M = [[T[i+2][j+2]+3*(i==j) for j in range(n)] for i in range(n)]
    if sum(m*x*x for m,x in S) != 20:
        assert S == [(4,1), (4,1)]
        assert all(sum(r)+3*r[0] == 3*z for r,z in zip(T,[4,1,1,1]))
        counts['kernel'] += 1
        return
    for B in product((False,True), repeat=n):
        Z = [i for i in range(n) if not B[i]]
        if det([[M[i][j] for j in Z] for i in Z]) == 0:
            if S == [(1,4),(2,1),(2,1)]:
                if M == [[1,2,2],[1,2,-4],[1,-4,2]]:
                    assert len(Z)==2 and 0 in Z
                else:
                    assert M == [[1,2,2],[1,-1,-1],[1,-1,-1]] and 1 in Z and 2 in Z
                counts['split singular'] += 1
                continue
            assert 1 <= sum(B) <= 2 and span(M,k,Z)
            counts['span'] += 1
            continue
        signs = set()
        for h in product(*[(-1,1) if f else (0,) for f in B]):
            A = [[M[i][j]+27*h[i]*(i==j) for j in range(n)] for i in range(n)]
            D = det([r[:] for r in A])
            N = det([[0]+v]+[[127*x]+row for x,row in zip(k,A)])
            assert D and abs(N)<235454*abs(D)
            signs.add((D<0) ^ (sum(x<0 for x in h)%2 == 1))
        assert len(signs) == 1
        counts['interval'] += 1


def smooth(x):
    if not x:
        return False
    while x%463 == 0:
        x //= 463
    return abs(x)>1 and 19600%x==0


def split_options():
    O = [(s, k) for s in range(1, 9) for k in (1, 2, 4) if s * k * k <= 20 and s * k % 2 == 0]

    def rec(S, j, v, w):
        if len(S) >= 2:
            yield S
        for i in range(j, len(O)):
            s, k = O[i]
            a = s * k * k
            b = s * (8 - k if k % 3 == 1 else 8 + k)
            if a <= v and b <= w:
                yield from rec(S + [(s, k)], i, v - a, w - b)
    yield from rec([], 0, 20, 32)

def split_mat(S):
    M = [1, 6, 6] + [s for s, k in S]
    N = len(M)
    Z = lcm(*M)

    def rec(T):
        i = len(T)
        if i == N:
            R = matmul(T, T)
            for j in range(N):
                R[j][j] -= 36
            if matmul(T, R) == [[3 * u for u in row] for row in R]:
                yield T
            return
        lead = [t[i] * M[j] // M[i] for j, t in enumerate(T)]
        m, k = S[i - 3]
        lists = []
        for j in range(i, N):
            n, h = S[j - 3]
            lim = isqrt((36 - m * k * k) * n // m)
            lists.append([x for x in range(-lim, lim + 1) if x * m % n == 0 and (x - k * h * n) % 3 == 0 and ((x * m // n - k * h * m) % 3 == 0)])
        for L in product(*lists):
            W = T + [lead + list(L)]
            n = len(W)
            if psd([[36 * (Z // M[j]) * (j == h) - sum((r * s * (Z // b) for r, s, b in zip(u, v, M))) for h, v in enumerate(W)] for j, u in enumerate(W)]):
                yield from rec(W)
    for t in (-3, 0):
        for u in product(*(tuple((a for a in range(-5, 6) if s * a % 2 == 0 and (s * a // 2 - s * k) % 3 == 0)) for s, k in S)):
            X = [s * a // 2 for a, (s, k) in zip(u, S)]
            Y = [s * k // 2 - b for b, (s, k) in zip(X, S)]
            if any((sum((2 * s + z * (1 if k % 3 == 2 else -1) for z, (s, k) in zip(V, S))) > 8 for V in (X, Y))):
                continue
            T = [[-2, 6, 6] + [s * k for s, k in S], [1, t, -3 - t] + X, [1, -3 - t, t] + Y]
            if psd([[36 * (Z // M[j]) * (j == h) - sum((r * s * (Z // b) for r, s, b in zip(u, v, M))) for h, v in enumerate(T)] for j, u in enumerate(T)]):
                yield from rec(T)


def verify():
    for t in (7,5):
        C = Counter()
        for p in range(380,464):
            if prime(p):
                disjoint(p,t,C)
        print('Disjoint', t, dict(C))
    C = Counter()
    for p in range(380,464):
        if prime(p):
            test(p,C)
    print('Mixed', dict(C))
    for L in (-3,6):
        possible = set()
        for d,g in DEGREES:
            k = (-3*L*d+231)%463-231
            for m in range(1,82):
                if not 462%m and m*g>=462 and m*k*k <= 21*(81-L*L):
                    possible.add(d)
        print('Eigenvalue',L, sorted(possible))
        assert possible == ({19600} if L==-3 else {9800,19600})
    C = Counter()
    for S in options():
        for T in matrices(S):
            C['matrices'] += 1
            if len(S)>=5:
                assert S == [(4,1)]*5
                C['circulant'] += 1
                continue
            endpoint(S,T,C)
    for S in split_options():
        for T in split_mat(S):
            assert S == [(1,4),(2,1),(2,1)]
            C['split matrices'] += 1
            endpoint(S,[r[1:] for r in T[1:]],C)
    print('Endpoint', dict(C))
    assert not any(smooth(x) and smooth(-127-x) for x in range(-19600,19601))
    print('No remaining degrees.')


if __name__ == '__main__':
    verify()
