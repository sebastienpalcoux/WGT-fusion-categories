"""Sign and trace restrictions on H_5 in the 5,7,11 packet case."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd
from more import five_quartets, period, legitimate
from pairs import centered, exponent_pairs

L = period(60)


def weights():
    codes = {}
    for (a,b),c in product(exponent_pairs(60),(1,7,11,77)):
        d = 2**a*3**b*c % L
        assert d not in codes
        codes[d] = a,b,c
    out = []
    for row in five_quartets(11,2,60):
        if len(set(row)) == 4 and sum(centered(-x,5) for x in row) != 0:
            continue
        if 126 in row:
            assert row == (99,126,126,154)
            continue
        out.append(tuple(sorted(codes[x] for x in row)))
    return out


def minima(T):
    Z = [2**a*3**b*c for a,b,c in T]
    D = [x*centered(-x,5) for x in Z]
    out = set()

    def masks(p,h,E,ix):
        allowed = []
        for k in range(16):
            V = [T[u][ix] for u in range(4) if not (k>>u & 1)]
            if 0 in V:
                continue
            if sum(D[u] for u in range(4) if not (k>>u & 1)) % p**min(E,h):
                continue
            if V and len({x%60 for x in V}) == len(V):
                if len(V)>1 or (E-V[0])%60:
                    continue
            if len(V) == 1 and V[0] < h and E != V[0]:
                continue
            allowed.append(k)
        return allowed

    for alpha in range(60):
        beta = (21-17*alpha)%60
        A,B = alpha,beta
        while A < max([2]+[a for a,b,c in T]):
            A+=60
        while B < max([2]+[b for a,b,c in T]):
            B+=60
        for K,H in product(masks(2,4,A,0),masks(3,3,B,1)):
            good = True
            for x,y in combinations(range(4),2):
                if T.count(T[x]) != 1 or T.count(T[y]) != 1:
                    continue
                i = (1<<x)|(1<<y)
                m = 5 * (2 if i&K==i else 1) * (3 if i&H==i else 1)
                if 2*gcd(Z[x],Z[y],16*27*77) <= m:
                    good = False
                    break
            if good:
                out.add((A,B,K,H))
    return sorted(out)


def exact_triples():
    odd = set()
    b = 0
    while 3**b <= (385+1)**2:
        for c in (1,5,7,11,35,55,77,385):
            d = 3**b*c
            if legitimate(0,b,c,(5,7,11),(1,1,2)) and abs(centered(d,7)) <= 1:
                odd.update((d,-d))
        b += 1
    for x,y in combinations_with_replacement(sorted(odd),2):
        z = -1-x-y
        if z < y or z not in odd:
            continue
        if all(gcd(t,u) > max([1]+[p for p in (5,7,11) if t%p and u%p])
               for t,u in combinations((x,y,z),2)):
            raise AssertionError((x,y,z))


def oriented(d):
    return (d*centered(-d,5)) % L


def meet(x,y):
    g = gcd(x,y,L)
    if g == 1:
        return False
    for p in (7,11):
        if x%p and y%p and 2*g <= p:
            return False
    return True


def lists():
    odd, even, moving = set(), set(), set()
    for (i,b),c in product(exponent_pairs(60),(5,35,55,385)):
        if i == b == 0 and c == 5:
            continue
        if i and b and c == 385:
            continue
        d = 2**i*3**b*c
        if abs(centered(d,7)) > 1:
            continue
        h = abs(centered(2*d,11))
        if h in (0,2):
            (even if i else odd).update((d%L,-d%L))
        elif not i and h == 1:
            moving.update((d%L,-d%L))
    return odd,even,moving


def two_patterns(T,K,entries):
    V = [2**a*3**b*c%L for a,b,c in T]
    Y = oriented(V[0])
    assert V[0] % 2 and len([x for x in V if x%2]) == 1
    W = [d for i,d in enumerate(V) if K>>i & 1]
    small = [oriented(d) for d in W if not d%2]
    odd,even,moving = [{d for d in D if all(meet(d,x) for x in W)} for D in entries]

    for a,choices in ((Y,even),(-Y,small)):
        for e in choices:
            f = (-1-a-e)%L
            if f not in choices:
                continue
            for b in odd:
                c = (b-e+f)%L
                if c in odd:
                    yield (a,b,c,e,f)
            for b in moving:
                c = (-b)%L
                if (b-c-e+f)%L == 0:
                    yield (a,b,c,e,f)
    b = Y
    for e,a in product(small,odd):
        f = (-1-a-e)%L
        if f not in even:
            continue
        c = (b-e+f)%L
        if c in odd:
            yield (a,b,c,e,f)


def seven():
    def k7(d):
        return centered(-d,7)

    def k11(d):
        return centered(-2*d,11)

    base = [99,330]
    other = [945,1134]
    terms = []
    for (a,b),c in product(exponent_pairs(60,1,4),(5,55)):
        d = 2**a*3**b*c%L
        if abs(k7(d)) != 1 or abs(k11(d)) > 2:
            continue
        if any(gcd(d,t,L) < 4 for t in base):
            continue
        if k11(d) and any(gcd(d,t,L) < 6 for t in other):
            continue
        terms.append(d)
    pairs = defaultdict(list)
    for x,y in combinations_with_replacement(terms,2):
        if gcd(x,y,L) >= 4:
            pairs[(x*k7(x)+y*k7(y))%L].append((x,y))
    for key in pairs:
        for a,b in product(pairs[key],pairs.get((430-key)%L,())):
            X = a+b
            if gcd(*X,*base,L) != 1:
                continue
            if any(gcd(x,y,L) < 4 for x,y in combinations(X,2)):
                continue
            if sum(k7(d)*k11(d) for d in X) != -2:
                continue
            if sum(k11(d)**2 for d in X) > 10:
                continue
            moved = [d for d in X if abs(k11(d)) == 1]
            if len(moved) not in (0,2) or len(set(moved)) > 1:
                continue
            raise AssertionError(X)


def verify():
    for a,b,sign in product(range(60),range(60),(-1,1)):
        M = 2**a*3**b*385
        if all((j*(M//p)+sign)%p == 0 for p,j in ((5,1),(7,1),(11,2))):
            assert (17*a+b)%60 == 21
    T = weights()
    assert len(T) == 5
    exact_triples()
    entries = lists()
    total, out = set(),set()
    for row in T:
        for A,B,K,H in minima(row):
            if (A,B) == (8,5):
                assert row == ((0,1,77),(3,2,77),(5,0,77),(5,5,1)) and K == 3
                continue       # excluded by the scaled dyadic trace
            total.add((A,B))
            for pattern in two_patterns(row,K,entries):
                assert row == ((0,2,11),(1,4,7),(3,0,77),(3,0,77))
                assert (K,H) == (15,13)
                out.add(tuple(centered(d,L) for d in pattern))
    assert sorted(total) == [(10,31),(61,4),(68,5)]
    assert out == {(945,99,385,-616,-330)}
    seven()
    print("Three packets 5,7,11   quartets 5   exponent pairs",sorted(total),
          "   survivors for m>=3   0")


if __name__ == '__main__':
    verify()

