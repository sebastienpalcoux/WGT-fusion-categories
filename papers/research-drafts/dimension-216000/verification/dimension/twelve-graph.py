"""Characteristic-two transport from the principal dyadic block.

Requires only twelve-hom.py. The phases in each local model are ordered
as 0,1,2 for the two choices of the primitive cubic root in that model.
All powers of two below are dyadic parts, not valuations.
"""
from collections import Counter, defaultdict
from functools import lru_cache, reduce
from itertools import permutations, product
from math import gcd
from operator import xor
from pathlib import Path
from runpy import run_path

legacy = run_path(str(Path(__file__).with_name("twelve-hom.py")))
profiles, mv, mm, dot, gauss = (
    legacy[s] for s in ("profiles", "mv", "mm", "dot", "gauss")
)

def dyadic(x):
    return x & -x

def positions(sizes):
    return tuple((i, h) for i, t in enumerate(sizes) for h in range(t))

def transpose(A):
    return tuple(zip(*A))

def complement(A):
    return tuple(tuple(3*(i == j)-x for j, x in enumerate(r))
                 for i, r in enumerate(A))

def canonical(m, M, a, U, V, e):
    # Order equal-weight positions using the degree-36 flag and dyadic part.
    d = tuple(dyadic(x) for x in a)
    isH = tuple(x == 4 for x in a)
    order = sorted(range(len(m)), key=lambda i: (m[i], not isH[i], d[i]))
    def image(p):
        def row(r):
            return tuple(r[i] for i in p)
        def rows(W):
            return tuple(sorted((row(r),t) for r,t in W))
        return (m, tuple(row(M[i]) for i in p), row(isH), row(d),
                rows(U), rows(V), e)
    return min(image(p) for p in permutations(range(len(m)))
               if all((m[i],isH[i],d[i]) == (m[j],isH[j],d[j])
                      for i,j in zip(p,order)))

def inputs():
    cases = Counter()
    for m, M, a, U, V, f in profiles():
        if m not in ((1,2,2,2,2), (2,)*6):
            continue
        n = len(m)
        for e in (2,3):
            if any((x-e*y)%5 for x,y in zip(mv(M,a),a)):
                continue
            A = [tuple(v-e*(i == k) for k,v in enumerate(r))
                 for i,r in enumerate(M)]
            A += [r for r,t in U+V if t == 1]
            if not any(a[i] == 4 and x[i]
                       for x in gauss(A,n) for i in range(n)):
                continue
            key = canonical(m,M,a,U,V,e)
            # Active dyadic parts are included in the classification.
            assert all((abs(dot(r,a)) == abs(3*f[n+i]))
                       for i,(r,t) in enumerate(U+V))
            p = next(p for p in permutations(range(n))
                     if key[0] == tuple(m[i] for i in p)
                     and key[1] == tuple(tuple(M[i][j] for j in p) for i in p)
                     and key[2] == tuple(a[i] == 4 for i in p)
                     and key[3] == tuple(dyadic(a[i]) for i in p)
                     and all(W2 == tuple(sorted((tuple(r[i] for i in p),t)
                                                for r,t in W))
                             for W,W2 in zip((U,V),key[4:6])))
            b = tuple(a[i] for i in p)
            active = tuple(dot(r,b)//3 for r,t in key[4]) + tuple(
                -dot(r,b)//3 for r,t in key[5])
            vals = b+active
            modulus = 2*max(map(dyadic,vals))
            cases[key+(tuple(x%modulus for x in vals),)] += 1
    assert sum(cases.values()) == 54
    return cases

def choices(row):
    ids = [i for i,x in enumerate(row) if x == -1]
    assert ids and all(x in (-1,2) for x in row)
    for tail in product((-1,1), repeat=len(ids)-1):
        out = [0]*len(row)
        for i,x in zip(ids,(1,)+tail):
            out[i] = x
        yield tuple(out)

@lru_cache(None)
def raw(m,M,U,V):
    # Reconstruct the signed matrix C from its anti-invariant part.
    # Entries returned as exponents of the local primitive cube root.
    neutral = tuple(i for i,t in enumerate(m) if t == 2)
    C0 = tuple(tuple(M[i][j] for j in neutral) for i in neutral)
    def rowpairs(W):
        return tuple(tuple(r[i] for i in neutral) for r,t in W if t == 2)
    def grams(rows):
        data = defaultdict(list)
        for P in product(*(choices(r) for r in rows)):
            G = mm(transpose(P),P)
            A = complement(G)
            if not all((v == 0 if x == 2 else abs(v) == 1)
                       for r,s in zip(C0,A) for x,v in zip(r,s)):
                continue
            if any(v != -x for r,s in zip(mm(P,A),P) for v,x in zip(r,s)):
                continue
            data[A].append(P)
        return data
    plus,minus = rowpairs(U),rowpairs(V)
    p,q = grams(plus),grams(minus)
    def canon(P,Q):
        ps = len(P)
        # Permute only repeated rows of the invariant data.
        def reorder(rows,W):
            it = {r:iter(sorted(v for k,v in zip(rows,W) if k == r))
                  for r in set(rows)}
            return tuple(next(it[r]) for r in rows)
        def orient(sign):
            W = []
            for row in P+Q:
                v = tuple(x*y for x,y in zip(row,sign))
                W.append(v if next(x for x in v if x) == 1
                         else tuple(-x for x in v))
            return reorder(plus,W[:ps]),reorder(minus,W[ps:])
        return min(orient(s) for s in product((-1,1),repeat=len(neutral)))
    reps = {canon(P,Q) for A in p.keys() & q.keys()
            for P,Q in product(p[A],q[A])
            if all(dot(x,y)%2 == 0 for x in P for y in Q)}
    assert len(reps) == 1
    P,Q = reps.pop()
    A = complement(mm(transpose(P),P))
    D,F = (complement(mm(B,transpose(B))) for B in (P,Q))
    G = tuple(tuple(x//2 for x in r) for r in mm(P,transpose(Q)))
    R = tuple(r+s+t for r,s,t in zip(A+P+Q,
              transpose(P)+D+transpose(G),transpose(Q)+G+F))
    assert all(x in (-1,0,1) for row in R for x in row)
    assert all(x == 9*(i == j) for i,row in enumerate(mm(R,R))
               for j,x in enumerate(row))
    t = m + tuple(w for r,w in U+V)
    pair = tuple(i for i,w in enumerate(t) if w == 2)
    pt = positions(t)
    def entry(i,j):
        u,h = pt[i]
        v,k = pt[j]
        if t[u] == 1 or t[v] == 1:
            return 0
        return ((-1)**(h+k) * R[pair.index(u)][pair.index(v)]) % 3
    C = tuple(tuple(entry(i,j) for j in range(27)) for i in range(27))
    for i,(u,h) in enumerate(pt):
        row = M[u] if u < len(m) else (U+V)[u-len(m)][0]
        for v,x in enumerate(row):
            vals = sorted(C[i][j] for j,(k,b) in enumerate(pt) if k == v)
            assert vals == ([1,2] if x == -1 else [0]*x)
    return C,t


def saturate(A):
    """Valid binary equations implied by integral equations A x = 0."""
    rows = [r for r in A if any(r)]
    eq = []
    while rows:
        r = rows.pop()
        u = reduce(gcd,r)
        r = [x//u for x in r]
        p = next(i for i,x in enumerate(r) if x % 2)
        eq.append(sum(2 << i for i,b in enumerate(r) if b % 2))
        rows = [[y*r[p]-x*t[p] for x,y in zip(r,t)]
                for t in rows]
        rows = [t for t in rows if any(t)]
    return eq

def odd_equations(C,t,n,h):
    # On the neutral-column span, each active value times three
    # is an integral combination of neutral values.
    pairs = sum(t[:n])
    A = []
    for i,(u,w) in enumerate(positions(t)):
        if i < pairs:
            continue
        s = 1 if u < n+(6 if n == 5 else 3) else -1
        coeff = (s,(-s-3)//2,(-s+3)//2)
        A.append([(3*(i == j)-(coeff[C[i][j]] if j < pairs else 0))*h[j]
                  for j in range(27)])
    return saturate(A)

def consistent(equations,unequal):
    # The low bit is the inhomogeneous term.
    pivots = []
    def eliminate(v):
        for p,row in pivots:
            if v & p:
                v ^= row
        return v
    for r in equations:
        v = eliminate(r)
        if v == 1:
            return False
        if v:
            pivots.append((1 << (v.bit_length()-1),v))
    return all(eliminate(2 << i) != 1 for i in unequal)

def members(mask):
    while mask:
        t = mask & -mask
        mask -= t
        yield t.bit_length()-1

def first(mask):
    return (mask & -mask).bit_length()-1

def partitions(C,h,ph,tau,degrees):
    # Distinct phases are necessarily in distinct dyadic blocks.
    @lru_cache(None)
    def values(mask):
        I = list(members(mask))
        if len(I) > 1 and max(h[i] for i in I) == 32:
            return ()
        out = []
        for row,v in zip(C,h):
            w = [0]*3
            for j in I:
                w[row[j]] += degrees[j]
            a,b = w[0]-w[2],w[1]-w[2]
            if a%v or b%v:
                return ()
            out.append((a//v)%2 + 2*((b//v)%2))
        return tuple(out)

    @lru_cache(None)
    def compatible(I,J):
        return all(values(I)[j] == values(I)[first(J)] for j in members(J)) \
           and all(values(J)[i] == values(J)[first(I)] for i in members(I))

    def join(A,B):
        return all(compatible(I,J) for I in A for J in B)

    @lru_cache(None)
    def step(mask):
        if not mask:
            return ((),)
        sub = mask
        L = []
        while sub:
            if sub & (mask & -mask) and values(sub) and compatible(sub,sub):
                im = sum(1 << tau[i] for i in members(sub))
                if im == sub:
                    top = (sub,)
                elif (im & sub) == 0 and values(im) and compatible(sub,im):
                    top = (sub,im)
                else:
                    top = ()
                if top:
                    for B in step(mask & ~(sub | im)):
                        if join(top,B):
                            L.append(top+B)
            sub = (sub-1) & mask
        return tuple(L)

    whole = [step(sum(1 << i for i in range(27) if ph[i] == s))
             for s in range(3)]
    for X,Y in product(*whole[:2]):
        if not join(X,Y):
            continue
        for Z in whole[2]:
            if join(X+Y,Z):
                pt = X+Y+Z
                yield pt,values

def signatures(parts,values,P,phase,tau):
    blocks = [g for g in parts if g & P]
    i = 0
    while i < len(blocks):
        row = first(blocks[i])
        for J in parts:
            if values(J)[row] and J not in blocks:
                blocks.append(J)
        i += 1
    ph = tuple(phase[first(g)] for g in blocks)
    t = tuple(blocks.index(sum(1 << tau[k] for k in members(g)))
              for g in blocks)
    R = tuple(tuple(values(j)[first(i)] for j in blocks) for i in blocks)
    return blocks,(ph,t,R)

@lru_cache(None)
def motion(ph,t,R):
    # All vertices that some automorphism moves outside their
    # own ternary-inversion orbit. Vertex zero is the root P.
    n = len(ph)
    features = [(ph[i],i == 0,t[i] == i,R[i][i],R[i][0],R[0][i])
                for i in range(n)]
    initial = {i:{j for j in range(n) if features[i] == features[j]}
               for i in range(n)}
    moves = set()
    def rec(f,p):
        if not p:
            moves.update(i for i,j in f.items() if j not in (i,t[i]))
            return
        i = min(p,key=lambda u:len(p[u]))
        for j in p[i]:
            if (t[j] not in p[t[i]] or R[i][t[i]] != R[j][t[j]]
                    or R[t[i]][i] != R[t[j]][j]):
                continue
            pairs = {i:j,t[i]:t[j]}
            left = {u:{v for v in opts if v not in pairs.values()
                       and all(R[k][u] == R[l][v] and R[u][k] == R[v][l]
                               for k,l in pairs.items())}
                    for u,opts in p.items() if u not in pairs}
            if all(left.values()):
                rec(f | pairs,left)
    rec({},initial)
    return frozenset(moves)


def solutions(case):
    m,M,H,d,U,V,e,ad = case
    C,t = raw(m,M,U,V)
    n = len(m)
    assert (n,len(U),len(V)) in ((5,6,3),(6,3,5))
    assert all(len(r)==n for r,w in U+V) and all(len(r)==n for r in M)
    pt = positions(t)
    phase = tuple(0 if i<n else 1 if i<n+len(U) else 2 for i,k in pt)
    tau = tuple(pt.index((i,t[i]-k-1)) for i,k in pt)
    degrees = tuple(ad[i] for i,k in pt)
    h = tuple(map(dyadic,degrees))
    base = odd_equations(C,t,n,h)
    A = [tuple(v-e*(i == k) for k,v in enumerate(r)) for i,r in enumerate(M)]
    A += [row for row,w in U+V if w == 1]
    A += [tuple(int(i == j) for j in range(n))
          for i,v in enumerate(d) if v >= 16]
    A += [row for (row,w),v in zip(U+V,ad[n:]) if dyadic(v) >= 16]
    candidates = defaultdict(list)
    for x in gauss(A,n):
        y = x+tuple(dot(r,x)%5 for r,w in U+V)
        contact = sum(1 << j for j,(i,k) in enumerate(pt) if y[i])
        candidates[contact].append(x)
    if not candidates:
        return
    Hmask = sum(1 << i for i,(k,j) in enumerate(pt)
                if k<n and H[k])
    high = sum(1 << i for i,v in enumerate(h) if v > 4)
    neutral = (1 << sum(m))-1
    pole = (0,-1,3,-3,1)  # 4k = x in F5, k signed
    for parts,values in partitions(C,h,phase,tau,degrees):
        equal = base[:]
        active_fixed = 0
        for g in parts:
            i = first(g)
            equal.extend((2 << i) ^ (2 << j) for j in members(g) if i != j)
            if phase[i] and g & (1 << tau[i]):
                active_fixed |= g
        for P in parts:
            if not (P & Hmask) or P & high:
                continue
            if any(not (P & (1 << tau[i])) for i in members(P)):
                continue
            I = tuple(k for i,(k,j) in enumerate(pt) if j == 0 and P & (1 << i))
            b = sig = movable = None
            for contact, vectors in candidates.items():
                if P & ~contact or active_fixed & contact:
                    continue
                W = [g for g in parts if g != P and g & contact]
                low = [first(g) for g in W if g & ~high]
                eq = equal + [1 ^ (2 << first(P))]
                eq += [(2 << i) ^ (2 << tau[i]) for i in low if not phase[i]]
                if not consistent(eq,low):
                    continue
                if b is None:
                    b,sig = signatures(parts,values,P,phase,tau)
                    movable = motion(*sig)
                if any(g in W and g & neutral and g & ~high and i not in movable
                       for i,g in enumerate(b)):
                    continue
                for x in vectors:
                    k = tuple(pole[x[i]] for i in I)
                    if k[0] < 0 or sum(m[i]*v*v for i,v in zip(I,k)) > 35:
                        continue
                    yield I,k,x,parts,P,b,sig,W,C,h,phase,tau

def inspect(case):
    m,M,H,d,U,V,e,ad = case
    out = Counter()
    for I,k,x,parts,P,b,sig,W,C,h,phase,tau in solutions(case):
        ph,t,R = sig
        inner = tuple(tuple((1 if e == 3 else -1)*M[i][j] for j in I)
                      for i in I)
        flags = tuple(H[i] for i in I)
        weights = tuple(m[i] for i in I)
        if len(I) == 1:
            row = weights[0]
            assert inner == ((1,),) and flags == (True,) and k in ((1,),(3,))
            assert (len(ph),ph.count(0)) in ((9,5),(27,9)) and all(R[0])
            if len(ph) == 27:
                assert row == 1 and len(parts) == 27
            else:
                assert any(g in W and ph[i] and i not in motion(*sig)
                           and min(h[j] for j in members(g)) == 4
                           for i,g in enumerate(b))
        elif weights == (1,2):
            row = 3
            assert inner == ((1,2),(1,2)) and all(flags)
            assert k in ((1,-3),(3,1))
            assert len(ph) in (1,3) and ph.count(0) == 1
        else:
            assert ph.count(0) in (2,3,4) and all(w == 2 for w in weights)
            if len(m) == 5:
                row = 4 if len(I) == 2 else 5
                assert inner == tuple(tuple(3*(i==j)-1 for j in I) for i in I)
                assert k[0] == 1 and (k == (1,-1) or sorted(k)==[-1,-1,1,1])
                assert flags == (True,)+(False,)*(len(I)-1)
            else:
                row = 6
                assert flags == (True,True,False,False) and k == (1,1,-1,-1)
                assert inner == tuple(tuple(1-3*(i+j==3) for j in range(4))
                                      for i in range(4))
        out[row] += 1
    return out

if __name__ == "__main__":
    data = inputs()
    counts = sum((inspect(case) for case in data),Counter())
    print(len(data),"models from",sum(data.values()),"lists")
    print([counts[i] for i in range(1,7)])
    assert [counts[i] for i in range(1,7)] == [558,140,20,150,12,16]

