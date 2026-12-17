"""Three index-one packets 5,11,17 with no seven."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod
from more import period
from pairs import centered, exponent_pairs

P = (5,11,17)
C = prod(P)
DIVISORS = tuple(c for c in range(1,C+1) if C%c==0)
L = period(60)
H = 16*27*55
W = 2*period(720)
U = period(240)
assert C==935 and L%H==W%L==W%U==U%(16*27*C)==0


def k(d,p):
    return centered(-d,p)


def eligible(a,b,c,base=False):
    factors = (2**a,3**b,gcd(c,5),gcd(c,11),gcd(c,17))
    d = 2**a*3**b*c
    if sum(u>1 for u in factors)<2:
        return False
    for p in P:
        if d%p:
            if 2*d<=p*max(factors):
                return False
            if (p!=17 or not base) and k(d,p)**2>p-3:
                return False
    return True


def quartets():
    # L does not see the prime 17. Keep its divisibility in the coordinates.
    codes = {}
    for (a,b),c in product(exponent_pairs(60),(1,11,17,187)):
        if eligible(a,b,c,base=True):
            d = 2**a*3**b*c%L
            assert d not in codes
            codes[d] = a,b,c
    odd = [d for d in codes if d%2]
    even = [d for d in codes if not d%2]
    assert (len(odd),len(even))==(74,5636)
    cost = {d:k(d,5)*d for d in codes}
    weight = {d:k(d,5)*k(d,11) for d in codes}

    def pair(x,y):
        g = gcd(x,y,H)
        if g%16==0 or g%27==0:
            return True
        a,b = codes[x][2]%17,codes[y][2]%17
        if not a and not b:
            g *= 17
        v = 5*(11 if x%11 and y%11 else 1)*(17 if a and b else 1)
        return 2*g>v

    # At least one mixed-parity pair, with a same-parity complement.
    M = 61*H
    assert L%M==0
    even_groups = defaultdict(list)
    for y in even:
        even_groups[y%M].append(y)
    mixed = defaultdict(list)
    for x,y in product(odd,even_groups):
        z = even_groups[y][0]
        mixed[(1-cost[x]-cost[z])%M,-1-weight[x]-weight[z]].append((x,y))
    lookup = {cost[y]%L:y for y in even}
    assert len(lookup)==len(even)
    out = set()
    for groups in ({x:[x] for x in odd},even_groups):
        for i,j in combinations_with_replacement(groups,2):
            u,v = groups[i][0],groups[j][0]
            key = (cost[u]+cost[v])%M,weight[u]+weight[v]
            for t,group in mixed.get(key,()):
                for x,y in product(groups[i],groups[j]):
                    z = lookup.get((1-cost[x]-cost[y]-cost[t])%L)
                    if z is None or z%M!=group:
                        continue
                    row = tuple(sorted((t,x,y,z)))
                    if row in out or gcd(*row,6*11)>1:
                        continue
                    if all(codes[d][2]%17==0 for d in row):
                        continue
                    if sum(k(d,11)**2 for d in row)>10:
                        continue
                    if len(set(row))==4 and sum(k(d,5) for d in row):
                        continue
                    if not all(pair(a,b) for a,b in combinations(row,2)):
                        continue
                    out.add(row)
    assert len(out)==12
    return sorted(tuple(sorted(codes[d] for d in row)) for row in out)


def lift(rows):
    assert 32*(2**720-1)%W==27*(3**720-1)%W==0
    lifted = {}
    for a,b,c in set().union(*rows):
        A = [a] if a<4 else range(a,725,60 if b else 180)
        B = [b] if b<3 else range(b,723,60)
        entries = []
        for u,v in product(A,B):
            d = 2**u*3**v*c%W
            assert d%L==2**a*3**b*c%L
            if abs(k(d,17))<=3:
                entries.append((d*k(d,5)%W,k(d,17)*k(d,5),(u,v,c)))
        lifted[a,b,c] = entries
    out = set()
    for row in rows:
        A,D,B,E = sorted((lifted[c] for c in row),key=len)
        sums = defaultdict(list)
        for (x,a,z),(y,b,w) in product(A,E):
            sums[(x+y)%W,a+b].append((a*a+b*b,z,w))
        for (x,a,z),(y,b,w) in product(B,D):
            for n,u,v in sums.get(((1-x-y)%W,-1-a-b),()):
                if n+a*a+b*b<=16:
                    out.add(tuple(sorted((z,w,u,v))))
    assert out=={((0,3,187),(3,0,187),(5,3,11),(8,1,17))}
    row = tuple(2**a*3**b*c for a,b,c in out.pop())
    assert row==(5049,1496,9504,13056)
    return row


def meet(a,b):
    z = gcd(a,b,16*27*C)
    return z>1 and all(2*z>p for p in P if a%p and b%p)


def budget(row):
    return all(sum(k(d,p)**2 for d in row)<=p-1 for p in P)


def no_odd_triple():
    odd = set()
    assert 3**20>(1+C)**2
    for b,c in product(range(20),DIVISORS):
        if eligible(0,b,c):
            d = 3**b*c
            odd.update((-d,d))
    assert len(odd)==104
    for a,b in combinations_with_replacement(sorted(odd),2):
        c = -1-a-b
        if c not in odd or c<b:
            continue
        t = a,b,c
        assert not (all(meet(x,y) for x,y in combinations(t,2)) and budget(t))


def odd_four(row):
    assert all(meet(x,y) for x,y in combinations(row,2))
    y = row[0]
    odd = set()
    even = defaultdict(list)
    for (a,b),c in product(exponent_pairs(240),(5,55,85,935)):
        if eligible(a,b,c):
            d = 2**a*3**b*c%U
            if a==0:
                if meet(d,y):
                    odd.add(d)
            else:
                for eta in (-1,1):
                    even[2*eta*d%U].append((eta,d))
    for d in row[1:]:
        for eta in (-1,1):
            even[2*eta*d%U].append((eta,d))
    count = 0
    matches = set()
    for z,w in product(odd,odd):
        if z%17==0 or (w%17 and z>w) or not meet(z,w):
            continue
        T = y,z,w
        if any(sum(k(x,p) for x in T)%2!=1 for p in P):
            continue
        if not budget(row+(z,w)):
            continue
        count += 1
        for signs in product((-1,1),repeat=3):
            R = [s*x for x,s in zip(T,signs)]
            for eta,d in even.get((-1-sum(R))%U,()):
                if not all(meet(d,t) for t in T):
                    continue
                if any(sum(k(x,p) for x in R)+2*eta*k(d,p)!=1 for p in P):
                    continue
                if d%5==0 and not budget(row+(z,w,d)):
                    continue
                matches.add((T,signs,d))
    assert count==2880 and matches=={((5049,4455,6885),(1,-1,1),3740)}


def verify():
    no_odd_triple()
    rows = quartets()
    row = lift(rows)
    odd_four(row)
    print("Packets 5,11,17   quartets 12   lifted 1   triples 2880   patterns 1   pairs 0")


if __name__=="__main__":
    verify()
