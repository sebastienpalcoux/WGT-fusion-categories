"""Proper positions at a mixed five beside ordinary or doubled seven and doubled eleven."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod
from more import lift_quartets, period
from pairs import centered, exponent_pairs


def quartets(q, j, n):
    assert q==11 and j in (1,2) and n==60
    P, J = (5, 7, q), (1, j, 2)
    H = 16*27*35*q
    L = period(n)
    assert L % H == 0

    def k(d,r):
        return centered(-(j if r==7 else 2 if r==11 else 1)*d,r)

    codes, odd, even = {}, [], []
    for (a,b),c in product(exponent_pairs(n),(1,7,q,7*q)):
        pp = [e for e in (2**a,3**b,gcd(c,7),gcd(c,q)) if e>1]
        if len(pp)<2:
            continue
        d = 2**a*3**b*c
        if abs(k(d,5))!=1 or abs(k(d,7))>2 or abs(k(d,q))>2:
            continue
        if any(2*d<=r*max(pp) for r in P if d%r):
            continue
        z = d % L
        assert z not in codes
        codes[z] = a,b,c
        (odd if a==0 else even).append(z)

    def pair(u,v):
        # At index two, omit the extra factor for a potentially moving pair.
        g = gcd(u,v,H)
        goal = prod(r for r in P if u%r and v%r and not ((r==7 and j==2 or r==11) and u==v))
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
        need = (-j-weights[x][0]-weights[z][0],-2-weights[x][1]-weights[z][1])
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
                        signs = [x for x in R if abs(k(x,11))==1]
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
        return centered(-2*d,q)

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
        goal = -2-sum(sign7(u,2)*kQ(u) for u in S)
        cap = 18-sum(kQ(u)**2 for u in R)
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


def verify():
    for j in (1,2):
        counts,rows = quartets(11,j,60)
        assert counts==(64,4721,36-2*j,10)
        places,six = seven(11,j,60,rows)
        assert len(places[1])==len(places[2])==3784
        assert len(six)==(10 if j==1 else 0)
        print("Mixed five, indices %s and 2   quartets %s   three-term rows 0" % (j,counts))


if __name__=="__main__":
    verify()
