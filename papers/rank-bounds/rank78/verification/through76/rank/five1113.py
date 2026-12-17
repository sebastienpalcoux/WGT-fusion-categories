"""The simultaneous ordinary packets 5,11,13 with two free primes."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod
from more import legitimate, period
from pairs import centered, exponent_pairs
DIVISORS=(1,5,11,13,55,65,143,715)

P = (5,11,13)
J = (1,1,1)
C = prod(P)
L = period(60)
H = 16*27*C
assert L % H == 0 and C == 715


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
    print("lists",len(odd),len(even),flush=True)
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
    print("quartets",len(out),flush=True)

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
    print("lifted",len(rows),flush=True)
    return rows,codes



def odd_four(q,r,rows):
    L = period(r)
    J = (5,11,q)

    def eligible(a,b,c):
        factors = (2**a,3**b,gcd(c,5),gcd(c,11),gcd(c,q))
        if sum(t>1 for t in factors) < 2:
            return False
        d = 2**a*3**b*c
        for p in J:
            if d%p and (2*d <= p*max(factors) or
                        abs(k(d,p)) > (1 if p==5 else 2 if p==11 else 3)):
                return False
        return True

    def meets(u,v):
        z = gcd(u,v,L)
        return z>1 and all(2*z>p for p in J if u%p and v%p)

    def budget(X):
        return all(sum(k(d,p)**2 for d in X) <= p-1 for p in J)

    powers = defaultdict(list)
    even = defaultdict(list)
    odd = set()
    for (a,b),c in product(exponent_pairs(r),DIVISORS):
        if not eligible(a,b,c):
            continue
        d = 2**a*3**b*c % L
        powers[d].append(a)
        if a:
            for s in (-1,1):
                even[2*s*d % L].append((s,d))
        elif d % 5 == 0:
            odd.add(d)
    omit_q = [d for d in odd if d % q]
    counts = Counter()
    for v in rows:
        if not all(d in powers for d in v):
            continue
        if not all(meets(x,y) for x,y in combinations(v,2)):
            continue
        counts['quartets'] += 1
        assert max(min(powers[d]) for d in v) >= 5
        assert sum(d%2 for d in v)==1
        y = next(d for d in v if d%2)
        assert y%q == 0
        for z,w in product(omit_q,odd):
            if w%q and z>w:
                continue
            T = y,z,w
            if not all(meets(x,t) for x,t in combinations(T,2)):
                continue
            if any(sum(k(x,p) for x in T)%2!=1 for p in J):
                continue
            if not budget(v+(z,w)):
                continue
            counts['triples'] += 1
            patterns = []
            for signs in product((-1,1),repeat=3):
                Z = [s*x for s,x in zip(signs,T)]
                for eta,d in even.get((-1-sum(Z)) % L,()):
                    if d%5 and d not in v:
                        continue
                    if any(sum(k(t,p) for t in Z)+2*eta*k(d,p)!=1 for p in J):
                        continue
                    if not all(meets(t,d) for t in T):
                        continue
                    patterns.append((signs,d))
            if patterns:
                counts['one'] += 1
            for (A,d),(B,e) in combinations(patterns,2):
                if sum(a!=b for a,b in zip(A,B))!=2 or not meets(d,e):
                    continue
                if d == e and d%5 and v.count(d)<2:
                    continue
                if not budget(v+(z,w)+tuple(x for x in (d,e) if x%5==0)):
                    continue
                raise AssertionError((v,T,A,d,B,e))
    data = counts['quartets'], counts['triples'], counts['one']
    assert data == (6,16072,14)

    print('Three packets 5,11,%d   quartets, triples, one pattern %s   two patterns 0' % (q,data))


def oddthree():
    D=set()
    for b,c in product(range(15),DIVISORS):
        assert 3**15>(1+C)**2
        d=3**b*c
        if allowed(0,b,c):
            D.update((d,-d))
    rows=set()
    for a,b in combinations_with_replacement(sorted(D),2):
        c=-1-a-b
        if c<b or c not in D:continue
        S=(a,b,c)
        if any(gcd(x,y)==1 or not pair(x,y)for x,y in combinations(S,2)):continue
        if not budget(S):continue
        rows.add(S)
    assert not rows
    print("odd",len(D),len(rows))

def verify():
    pairs = {(a,b) for a,b,s in product(range(2,62),range(2,62),(-1,1))
             if all((2**a*3**b*(C//p)+s)%p==0 for p in P)}
    assert pairs and all(a%4==2 for a,b in pairs)
    oddthree()
    rows,codes=quartets()
    odd_four(13,60,rows)
    return rows,codes
if __name__=="__main__":verify()
