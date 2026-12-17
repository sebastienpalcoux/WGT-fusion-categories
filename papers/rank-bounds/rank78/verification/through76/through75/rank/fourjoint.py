"""The simultaneous ordinary packets 5,7,11,13 with two free primes."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod
from more import legitimate, period
from pairs import centered, exponent_pairs
from fourpack import exact_triples, DIVISORS

P = (5,7,11,13)
J = (1,1,1,1)
C = prod(P)
L = period(60)
H = 16*27*C
assert L % H == 0 and C == 5005


def k(d,p):
    return centered(-d,p)


def pair(x,y):
    """Omit the test on reaching a truncated power of two or three."""
    g = gcd(x,y,H)
    bound = prod(p for p in P if x%p and y%p)
    return g%16 == 0 or g%27 == 0 or 2*g > bound


def allowed(a,b,c):
    if not legitimate(a,b,c,P,J):
        return False
    d = 2**a*3**b*c
    return all(k(d,p)**2 <= p-3 for p in P)


def budget(row):
    return all(sum(k(x,p)**2 for x in row) <= p-1 for p in P)


def quartets():
    # Distinct residues have well-defined coordinates by direct test.
    codes = {}
    for (a,b),c in product(exponent_pairs(60),[d for d in DIVISORS if d%5]):
        if not allowed(a,b,c):
            continue
        d = 2**a*3**b*c % L
        assert d not in codes
        codes[d] = a,b,c
    odd = [x for x in codes if x%2]
    even = [x for x in codes if not x%2]
    assert (len(odd),len(even)) == (98,7085)
    costs = {d:k(d,5)*d for d in codes}
    weights = {d:tuple(k(d,5)*k(d,p) for p in P[1:]) for d in codes}

    # Group modulo H, matching the signed sum there and all cross sums.
    even_groups = defaultdict(list)
    for y in even:
        even_groups[y%H].append(y)
    mixed = defaultdict(set)
    for x,y in product(odd,even_groups):
        z = even_groups[y][0]
        need = tuple(-1-i-j for i,j in zip(weights[x],weights[z]))
        mixed[(1-costs[x]-costs[z])%H,need].add((x,y))
    lookup = {costs[y]%L:y for y in even}
    assert len(lookup) == len(even)
    out = set()
    for groups in ({x:[x] for x in odd}, even_groups):
        for I,K in combinations_with_replacement(groups,2):
            u,v = groups[I][0], groups[K][0]
            key = (costs[u]+costs[v])%H, tuple(i+j for i,j in zip(weights[u],weights[v]))
            for t,group in mixed.get(key,()):
                for x,y in product(groups[I],groups[K]):
                    z = lookup.get((1-costs[x]-costs[y]-costs[t])%L)
                    if z is None or z%H != group:
                        continue
                    R = tuple(sorted((x,y,z,t)))
                    if R in out or gcd(*R,6*C) != 1:
                        continue
                    if any(not pair(a,b) for a,b in combinations(R,2)) or not budget(R):
                        continue
                    if len(set(R)) == 4 and sum(k(d,5) for d in R):
                        continue
                    out.add(R)
    assert len(out) == 268

    # Repeat the signed sum on all representatives at the lifted modulus.
    W = 2*period(360)
    assert W%L == 0 and 32*(2**360-1)%W == 0 and 27*(3**360-1)%W == 0
    lifted = {}
    for d in set().union(*out):
        a,b,c = codes[d]
        A = [a] if a<4 else range(a,365,60 if b else 180)
        B = [b] if b<3 else range(b,363,60)
        lifted[d] = {k(d,5)*2**u*3**v*c%W for u,v in product(A,B)}
        assert all(z%L == costs[d]%L for z in lifted[d])
    rows = []
    for R in sorted(out):
        A,B,U,V = (lifted[x] for x in R)
        sums = {(a+b)%W for a,b in product(A,B)}
        if any((1-u-v)%W in sums for u,v in product(U,V)):
            rows.append(R)
    assert len(rows) == 13
    return rows,codes


def seven(rows):
    # Test every completion with just three proper positions at seven.
    choices = defaultdict(list)
    for (a,b),c in product(exponent_pairs(60),(5,55,65,715)):
        if not allowed(a,b,c):
            continue
        d = 2**a*3**b*c % L
        choices[abs(k(d,7))].append(d)
    assert (len(choices[1]),len(choices[2])) == (2918,2872)
    index = defaultdict(list)
    for d in choices[1]:
        index[k(d,7)*d%L].append(d)
    left = []
    for R in rows:
        base = tuple(x for x in R if x%7)
        n = sum(k(x,7)**2 for x in base)
        assert n in (1,5)
        if n==1:
            left.append(R)
        target = 1-sum(x*k(x,7) for x in base)
        for u in (choices[2] if n==1 else (0,)):
            for v in index.get((target-u*k(u,7))%L,()):
                extra = (u,v) if u else (v,)
                V = R+extra
                if any(not pair(x,y) for x,y in combinations(V,2)):
                    continue
                if gcd(*base,*extra,L) != 1 or not budget(V):
                    continue
                if any(sum(k(x,7)*k(x,p) for x in V)!=-1 for p in (11,13)):
                    continue
                raise AssertionError((R,extra))
    assert len(left) == 5
    return left


def small_two():
    R = (1001,286,364,924)
    D = []
    for a,b,c in product(range(4),range(46),(5,55,65,715)):
        if not allowed(a,b,c):
            continue
        d = 2**a*3**b*c
        if abs(k(d,7)) != 1:
            continue
        if any(2*gcd(x,d) <= prod(p for p in P if x%p and d%p) for x in R):
            continue
        D.append((d,k(d,7)*d,k(d,7)*k(d,11),k(d,7)*k(d,13)))
    assert len(D) == 117
    T = (-285,-1,-1)
    pairs = defaultdict(list)
    for x,y in combinations_with_replacement(D,2):
        t = tuple(x[i]+y[i] for i in (1,2,3))
        pairs[t].append((x[0],y[0]))
    for x,y,z in combinations_with_replacement(D,3):
        t = (T[0]-x[1]-y[1]-z[1],T[1]-x[2]-y[2]-z[2],T[2]-x[3]-y[3]-z[3])
        for u,v in pairs.get(t,()):
            extra = x[0],y[0],z[0],u,v
            if gcd(286,*extra) != 1 or not budget(R+extra):
                continue
            if any(not pair(a,b) for a,b in combinations(extra,2)):
                continue
            raise AssertionError(extra)


def odd_four(rows):
    odds = []
    evens = defaultdict(list)
    for (a,b),c in product(exponent_pairs(60),DIVISORS):
        if not allowed(a,b,c):
            continue
        d = 2**a*3**b*c % L
        if a:
            for s in (-1,1):
                evens[2*s*d%L].append((s,d))
        elif not d%5:
            odds.append(d)
    def good(x,y):
        return gcd(x,y,L)>1 and pair(x,y)
    stats = Counter()
    for V in rows:
        y = next(x for x in V if x%2)
        for z,w in combinations_with_replacement(odds,2):
            T = (y,z,w)
            if not all(good(x,t) for x,t in combinations(T,2)):
                continue
            if any(sum(k(x,p) for x in T)%2 != 1 for p in P):
                continue
            if not budget(V+(z,w)):
                continue
            stats['triples'] += 1
            patterns = []
            for signs in product((-1,1),repeat=3):
                rhs = -1-sum(x*s for x,s in zip(T,signs))
                for eta,d in evens.get(rhs%L,()):
                    if d%5 and d not in V:
                        continue
                    if any(sum(k(x,p)*s for x,s in zip(T,signs))+2*eta*k(d,p)!=1 for p in P):
                        continue
                    if all(good(x,d) for x in T):
                        patterns.append((signs,d))
            if patterns:
                stats['one'] += 1
            for (a,d),(b,e) in combinations(patterns,2):
                if sum(x!=y for x,y in zip(a,b))!=2 or not good(d,e):
                    continue
                if d==e and d%5:
                    continue
                if not budget(V+(z,w)+tuple(x for x in (d,e) if x%5==0)):
                    continue
                raise AssertionError((V,T,a,d,b,e))
    assert (stats['triples'],stats['one']) == (6066,23)


def verify():
    crt = {(a,b) for a,b,s in product(range(2,62),range(2,62),(-1,1))
           if all((2**a*3**b*(C//p)+s)%p==0 for p in P)}
    assert crt == {(3,45),(15,21),(27,57),(39,33),(51,9)}
    raw,codes = quartets()
    rows = seven(raw)
    from fourrepeat74 import EXPECTED
    assert tuple(rows)==EXPECTED
    for R in rows:
        assert len(set(R)) == 4 and sum(x%2 for x in R) == 1
        assert 2079 not in R
        if max(codes[x][0] for x in R) <= 3:
            assert tuple(sorted(R)) == (286,364,924,1001)
    small_two()
    exact_triples()
    odd_four(rows)
    print("Four ordinary packets   quartets 268,13,5   triples 6066,23   two patterns 0")


if __name__ == '__main__':
    verify()

