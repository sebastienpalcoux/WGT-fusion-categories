"""Principal proper five labels, mixed only with two, and packets at 7 and q."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod
from more import lift_quartets, period
from pairs import centered, exponent_pairs


def quartets(q, j, n):
    P, J = (5, 7, q), (1, j, 1)
    H = 16*27*35*q
    L = period(n)
    assert L % H == 0

    def k(d,r):
        return centered(-(j if r==7 else 1)*d,r)

    codes, odd, even = {}, [], []
    for (a,b),c in product(exponent_pairs(n),(1,7,q,7*q)):
        pp = [e for e in (2**a,3**b,gcd(c,7),gcd(c,q)) if e>1]
        if len(pp)<2:
            continue
        d = 2**a*3**b*c
        if abs(k(d,5))!=1 or abs(k(d,7))>2 or k(d,q)**2>q-3:
            continue
        if any(2*d<=r*max(pp) for r in P if d%r):
            continue
        z = d % L
        assert z not in codes
        codes[z] = a,b,c
        (odd if a==0 else even).append(z)

    def pair(u,v):
        # Omit the extra factor seven on the potentially moving pair.
        g = gcd(u,v,H)
        goal = prod(r for r in P if u%r and v%r and not (r==7 and j==2 and u==v))
        return g%16==0 or g%27==0 or 2*g>goal

    costs = {d:k(d,5)*d for d in codes}
    weights = {d:tuple(k(d,5)*k(d,p) for p in P[1:]) for d in codes}
    even_groups = defaultdict(list)
    for y in even:
        even_groups[y%H].append(y)
    mixed = defaultdict(set)
    for x,y in product(odd,even_groups):
        z = even_groups[y][0]
        if not pair(x,z):
            continue
        need = (-j-weights[x][0]-weights[z][0],-1-weights[x][1]-weights[z][1])
        mixed[(1-costs[x]-costs[z])%H,need].add((x,y))
    lookup = defaultdict(list)
    for y in even:
        lookup[costs[y]%L].append(y)
    rows = set()
    for groups in ({x:[x] for x in odd},even_groups):
        for I,K in combinations_with_replacement(groups,2):
            u,v = groups[I][0],groups[K][0]
            key = (costs[u]+costs[v])%H, tuple(i+b for i,b in zip(weights[u],weights[v]))
            for t,group in mixed.get(key,()):
                for x,y in product(groups[I],groups[K]):
                    for z in lookup.get((1-costs[x]-costs[y]-costs[t])%L,()):
                        if z%H != group:
                            continue
                        R = tuple(sorted((x,y,z,t)))
                        if R in rows or gcd(*R,6*35*q)!=1:
                            continue
                        if any(not pair(a,b) for a,b in combinations(R,2)):
                            continue
                        if any(sum(k(x,r)**2 for x in R)>m*(r-m) for r,m in zip(P,J)):
                            continue
                        if j==2:
                            signs = [x for x in R if abs(k(x,7))==1]
                            if len(signs)>2 or len(set(signs))>1:
                                continue
                        rows.add(R)
    final = lift_quartets(sorted(rows),q,n)
    return (len(odd),len(even),len(rows),len(final)), [[codes[x] for x in T] for T in final]


def seven(q,j,n,rows):
    L,H = period(n),16*27*35*q

    def k7(d):
        return centered(-j*d,7)

    def kQ(d):
        return centered(-d,q)

    def sign7(d,rep):
        if j==1:
            return k7(d)
        c = k7(d)
        assert abs(c)==rep
        return c//rep

    def pair(u,v):
        g = gcd(u,v,H)
        goal = 7*(q if u%q and v%q else 1)
        return g%16==0 or g%27==0 or 2*g>goal

    places = {1:{},2:{}}
    for (a,b),c in product(exponent_pairs(n),(1,5,q,5*q)):
        pp = [e for e in (2**a,3**b,gcd(c,5),gcd(c,q)) if e>1]
        if len(pp)<2:
            continue
        d = 2**a*3**b*c
        if abs(k7(d))>2 or kQ(d)**2>q-3:
            continue
        if any(2*d<=r*max(pp) for r in (7,q) if d%r):
            continue
        z = d % L
        assert z not in places[abs(k7(z))]
        places[abs(k7(z))][z] = a,b,c
    table = defaultdict(list)
    for d in places[1]:
        table[(sign7(d,1)*d)%L].append(d)
    survivors = []
    for row in rows:
        R = [2**a*3**b*c%L for a,b,c in row]
        assert sum(x%2 for x in R)==1
        S = [d for d in R if d%7]
        assert len(S) in (1,2) and (j==1 or len(S)==1)
        if j==2:
            assert abs(k7(S[0]))==2
        if j==1 and len(S)==2:
            assert sorted(abs(k7(x)) for x in S)==[1,2]
        if j==1 and len(S)==1:
            assert abs(k7(S[0]))==1
            survivors.append(row)
        base = sum(sign7(u,2)*u for u in S)
        goal = -1-sum(sign7(u,2)*kQ(u) for u in S)
        cap = q-1-sum(kQ(u)**2 for u in R)
        for d in (places[2] if len(S)==1 else [0]):
            for e in table.get((1-base-(sign7(d,2)*d if d else 0))%L,()):
                rem = [d,e] if d else [e]
                if sum(sign7(u,abs(k7(u)))*kQ(u) for u in rem)!=goal:
                    continue
                if sum((j if u==e else 1)*kQ(u)**2 for u in rem)>cap:
                    continue
                X = S+rem
                if gcd(*X,30*q)!=1:
                    continue
                if any(not pair(u,v) for u,v in combinations(X,2)):
                    continue
                raise AssertionError((row,rem))
    return places, survivors


def two_pairs(places,rows):
    # Only used at q=11, j=1.  Both paired terms have the same
    # two-exponent. When the period is 180 rather than 60, keep
    # all three representatives of this exponent class.
    L,H = period(60),16*27*35*11

    def k(d,p=7):
        return centered(-d,p)

    def pair(x,y):
        g = gcd(x,y,H)
        goal = 7*(11 if x%11 and y%11 else 1)
        return g%16==0 or g%27==0 or 2*g>goal

    code = places[1]
    odds = [x for x in code if x%2]
    evens = [x for x in code if not x%2]
    assert (len(odds),len(evens))==(42,3743)
    groups = defaultdict(list)
    for x in evens:
        a = code[x][0]
        groups[a if a<4 else 4+(a-4)%60].append(x)
    for row in rows:
        R = [2**a*3**b*c%L for a,b,c in row]
        U, = [d for d in R if d%7]
        assert abs(k(U))==1
        limit = 10-sum(k(v,11)**2 for v in R)
        target = -1-k(U)*k(U,11)
        eq = 1-k(U)*U
        other = defaultdict(list)
        for X in (evens if U%2 else odds):
            if pair(U,X):
                other[(k(X)*X)%L].append(X)
        for a,Z in groups.items():
            for Y,W in combinations_with_replacement(Z,2):
                for X in other.get((eq-2*(k(Y)*Y+k(W)*W))%L,()):
                    if 2*k(Y,11)**2+2*k(W,11)**2+k(X,11)**2>limit:
                        continue
                    if 2*k(Y,11)*k(Y)+2*k(W,11)*k(W)+k(X,11)*k(X)!=target:
                        continue
                    if gcd(X,Y,W,U,330)!=1:
                        continue
                    if any(not pair(u,v) for u,v in combinations((X,U,Y,W),2)):
                        continue
                    if a<4 and max(code[X][0],code[U][0])>a+1:
                        continue
                    if a<4 and max(t[0] for t in row)>a:
                        continue
                    raise AssertionError((row,X,Y,W))


def verify():
    expected = {(13,1):(38,1874,14,14,6), (13,2):(38,1885,6,6,0),
                (11,1):(64,4721,35,11,11), (11,2):(64,4721,33,11,0)}
    for (q,j),counts in expected.items():
        n = 36 if q==13 else 60
        info,rows = quartets(q,j,n)
        places,rest = seven(q,j,n,rows)
        assert (*info,len(rest))==counts
        if q==11 and j==1:
            assert all(c%11==0 for row in rest for a,b,c in row if a==0)
            two_pairs(places,rest)
        if q==13 and j==1:
            odd = [r for r in rest if (0,0,91) in r or (0,3,13) in r]
            assert len(odd)==1 and sorted(odd[0])==[(0,0,91),(2,0,91),(4,1,13),(7,0,7)]
        print("Mixed five, packets 7,%d, index %d"% (q,j),counts)

if __name__=="__main__":
    verify()
