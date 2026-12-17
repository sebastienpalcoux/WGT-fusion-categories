"""The uniform ordinary table at 12 * 54000**2.

Run with Python 3.10+ without -O, alongside twelve-graph.py and twelve-hom.py.
No data files or nonstandard packages are used. Block sets are bit masks.
Phases 0,1,2 are local exponents. Dyadic parts are powers of two.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("run with assertions enabled")

G = run_path(str(Path(__file__).with_name("twelve-graph.py")))
profiles, gauss, dot, mv, mm, dyadic, positions, raw = (
    G[s] for s in "profiles gauss dot mv mm dyadic positions raw".split()
)
odd_equations, partitions, first, members, consistent, signatures, motion = (
    G[s] for s in "odd_equations partitions first members consistent signatures motion".split()
)


def equations(M, e, U, V):
    A = [tuple(v-e*(i == j) for j, v in enumerate(r)) for i, r in enumerate(M)]
    A.extend(r for r, w in U+V if w == 1)
    return A


def models():
    """The 24+30 lists. Discard only data invisible to the tests below."""
    tally = Counter()
    for m, M, a, U, V, f in profiles():
        if m not in ((1, 2, 2, 2, 2), (2,)*6):
            continue
        n = len(m)
        for e in (2, 3):
            if any((x-e*y) % 5 for x, y in zip(mv(M, a), a)):
                continue
            if not any(y == 4 and u for x in gauss(equations(M, e, U, V), n)
                       for y, u in zip(a, x)):
                continue
            assert (n, e, len(U), len(V)) in ((5, 3, 6, 3), (6, 2, 3, 5))
            assert f == a + tuple(dot(r, a)//3 for r,w in U) + tuple(
                -dot(r, a)//3 for r,w in V)
            assert min(map(dyadic, f)) == 4
            assert all(v == 4 or v % 5 == 0 for v in a)
            assert n == 6 or a[0] == 4
            active = [(v,w) for v,(r,w) in zip(f[n:],U+V) if v % 5]
            assert sorted(active) == ([(4,2)]*3 if n == 5 else [(-8,1),(-8,2)])
            # Sort first by weights, then degree-36 status, then dyadic part.
            # Only the residues modulo twice the greatest dyadic part enter
            # the binary transport tests. Include all of them in the key.
            key = tuple((u, v != 4, dyadic(v)) for u,v in zip(m,a))
            mod = 2*max(map(dyadic, f))
            def image(p):
                def row(r):
                    return tuple(r[j] for j in p)
                def rows(A):
                    return tuple(sorted((row(r),w) for r,w in A))
                b, D, F = row(a), rows(U), rows(V)
                full = b + tuple(dot(r,b)//3 for r,w in D) + tuple(
                    -dot(r,b)//3 for r,w in F)
                free = tuple(x == 4 for x in b)
                assert tuple(bool(x % 5) for x in full) == free + tuple(
                    bool(dot(r,free) % 5) for r,w in D+F)
                return (m, tuple(row(M[i]) for i in p), free, tuple(map(dyadic,b)),
                        D, F, e, tuple(x % mod for x in full))
            model = min(image(p) for p in permutations(range(n))
                        if [key[i] for i in p] == sorted(key))
            tally[model] += 1
    assert sum(v for k,v in tally.items() if len(k[0]) == 5) == 24
    assert sum(v for k,v in tally.items() if len(k[0]) == 6) == 30
    return tally


def local_choices(model):
    """Repeat the block tests allowing all height-four contacts."""
    m, M, H, d, U, V, e, ad = model
    n = len(m)
    C, t = raw(m, M, U, V)
    pt = positions(t)
    phase = tuple(0 if i < n else 1 if i < n+len(U) else 2 for i,k in pt)
    tau = tuple(pt.index((i,t[i]-k-1)) for i,k in pt)
    degrees = tuple(ad[i] for i,k in pt)
    h = tuple(map(dyadic,degrees))
    base = odd_equations(C,t,n,h)
    A = equations(M,e,U,V)
    A.extend(tuple(int(i == j) for j in range(n))
             for i,v in enumerate(d) if v == 32)
    A.extend(r for (r,w),v in zip(U+V,ad[n:]) if dyadic(v) == 32)
    vectors = defaultdict(list)
    for x in gauss(A,n):
        y = x + tuple(dot(r,x) % 5 for r,w in U+V)
        contact = sum(1 << j for j,(i,k) in enumerate(pt) if y[i])
        vectors[contact].append(x)
    if not vectors:
        return
    root_choices = sum(1 << j for j,(i,k) in enumerate(pt) if i < n and H[i])
    low = sum(1 << j for j,v in enumerate(h) if v == 4)
    neutral = (1 << sum(m))-1
    lift = (0,-1,3,-3,1)  # 4 k_i = x_i at a mark
    for parts, values in partitions(C,h,phase,tau,degrees):
        same = base[:]
        fixed = 0
        for g in parts:
            i = first(g)
            same.extend((2 << i) ^ (2 << j) for j in members(g) if i != j)
            if phase[i] and g & (1 << tau[i]):
                fixed |= g
        for P in parts:
            if not (P & root_choices) or P & ~low:
                continue
            if any(not (P & (1 << tau[j])) for j in members(P)):
                continue
            I = tuple(i for j,(i,k) in enumerate(pt) if k == 0 and P & (1 << j))
            b = None
            for contact, X in vectors.items():
                if (P & ~contact) or (fixed & contact):
                    continue
                W = [g for g in parts if g != P and g & contact]
                need = [first(g) for g in W if g & low]
                eq = same + [1 ^ (2 << first(P))]
                eq.extend((2 << i) ^ (2 << tau[i]) for i in need if not phase[i])
                if not consistent(eq,need):
                    continue
                if b is None:
                    b,sig = signatures(parts,values,P,phase,tau)
                    moved = motion(*sig)
                if any(g in W and g & neutral and g & low and i not in moved
                       for i,g in enumerate(b)):
                    continue
                for x in X:
                    k = tuple(lift[x[i]] for i in I)
                    if k[0] < 0 or sum(m[i]*v*v for i,v in zip(I,k)) > 35:
                        continue
                    yield I,k,x,parts,P,b,sig,W,C,h,phase,tau


def fails_active_line(m, rows, x):
    """A nonzero obstruction forces a witness other than degree 72."""
    adj = tuple(tuple(2*r[j]//w for r in rows) for j,w in enumerate(m))
    y = mv(rows,x)
    assert any(v % 5 for v in y)
    return any((v-18*u) % 5 for v,u in zip(mv(mm(rows,adj),y),y))


def check(model, sol):
    m, M, H, d, U, V, e, ad = model
    I, k, x, parts, P, b, sig, W, C, h, phase, tau = sol
    n, count = len(m), len(b)
    t = m + tuple(w for r,w in U+V)
    pt = positions(t)
    ph, perm, R = sig
    free = H + tuple(bool(dot(r,H) % 5) for r,w in U+V)
    y = x + tuple(dot(r,x) % 5 for r,w in U+V)
    if any(y[i] and not free[i] for g in b if g != P
           for j in members(g) for i,_ in (pt[j],)):
        return False
    plus = 1 if e == 3 else 2
    if count in (1,3):
        assert all(H[i] for i in I)
        weights = tuple(m[i] for i in I)
        R0 = tuple(tuple((1 if e == 3 else -1)*M[i][j] for j in I) for i in I)
        assert (weights, R0) in (((1,2), ((1,2),)*2), ((2,2,2), ((1,1,1),)*3))
        assert all(v % 5 == 0 for v in mv(R0,k)) and all(v % 5 for v in k)
    elif count == 9:
        ids = [i for i,g in enumerate(b) if i < perm[i] and g in W
               and ph[i] and i not in motion(*sig)
               and min(h[j] for j in members(g)) == 4]
        assert len(ids) == 1
        g = b[ids[0]]
        assert ph[ids[0]] == plus
        J = [pt[j][0]-n for j in members(g)]
        assert len(set(J)) == len(J) and all((U+V)[j][1] == 2 for j in J)
        assert fails_active_line(m,tuple((U+V)[j][0] for j in J),x)
    elif count == 4:
        assert ph == (0,0,1,2) and perm == (0,1,2,3)
        assert R == ((1,1,1,1),(0,1,0,0),(0,1,1,0),(0,1,0,1))
        # Rows on the five-free active orbits. Columns on each pair of
        # opposite primitive phase. Pair entries of C are powers of xi.
        J = [j for j,(i,k) in enumerate(pt) if not k and i >= n and free[i]]
        assert all(phase[j] == plus for j in J)
        a = tuple(t[pt[j][0]] for j in J)
        weights = (1,1,1) if n == 5 else (2,1)
        assert a == ((2,2,2) if n == 5 else (2,1))
        assert sum(w for j,w in zip(J,weights) if any(g & (1 << j) for g in W)) >= 2
        for v in range(n,len(t)):
            if phase[pt.index((v,0))] == plus:
                continue
            assert t[v] == 2
            column = []
            for j in J:
                pair = sorted(C[j][l] for l,(i,k) in enumerate(pt) if i == v)
                assert pair in ([0,0],[1,2])
                column.append(2 if pair == [0,0] else -1)
            assert dot(weights,column) == 0
            assert sorted(column) == ([-1,-1,2] if n == 5 else [-1,2])
    else:
        assert count == 27 and len(parts) == 27
        assert m == (1,2,2,2,2) and e == 3 and I == (0,) and P == 1
        assert t == (1,) + (2,)*13 and set(h) == {4}
        assert x == (x[0],x[0],0,0,0) and x[0]
        assert V == (((1,-1,-1,-1,-1),2),)*3
        assert set(U) == {(tuple(1 if not j else 2 if j in edge else -1
                                for j in range(5)),2)
                          for edge in combinations(range(1,5),2)}
        assert set(b) == {1 << j for j in range(27)}
        for i,g in enumerate(b):
            j = first(g)
            assert perm[i] == b.index(1 << tau[j])
            assert ph[i] == phase[j]
            u = pt[j][0]
            if not ph[i]:
                assert (g in W) == (u == 1)
                continue
            row = (U+V)[u-n][0]
            assert (g in W) == (row[1] == 2)
            if g in W:
                assert fails_active_line(m,(row,),x)
                assert sum(2*v*v//w for v,w in zip(row,m)) == 12
            for l,q in enumerate(b):
                if not ph[l] and l:
                    v = pt[first(q)][0]
                    assert (R[i][l] == 1) == (row[v] == 2)
    return True


def main():
    cases = models()
    print("signed lists and distinct models", sum(cases.values()), len(cases))
    assert len(cases) == 12
    before, after = Counter(), Counter()
    for model in cases:
        for sol in local_choices(model):
            key = len(model[0]), len(sol[5])
            before[key] += 1
            if check(model, sol):
                after[key] += 1
    print("neutral orbits, reachable blocks, before and after the new support test")
    for i,j in sorted(before):
        print(i,j,before[i,j],after[i,j])
    print("total",sum(before.values()),sum(after.values()))
    assert sum(before.values()) == 928
    assert after == {(5,1):20,(5,3):20,(5,4):126,(5,9):30,(5,27):2,(6,1):12,(6,4):16}
    print("all branch assertions passed")


if __name__ == "__main__":
    main()
