"""Two packet primes at seven and thirteen, no restriction on the 2,3,5 powers."""
from collections import defaultdict
from itertools import combinations, product
from math import gcd, prod, isqrt
from pairs import centered
from twoodd import profiles, candidates

P = (3,5,7,13)
C = prod(P)
W = 9*25*gcd(3**120-1,5**120-1)
L = 16*9*25*gcd(2**60-1,3**60-1,5**60-1)
assert W%C == L%C == 0
assert all(pow(x,124,W)==pow(x,4,W) for x in (3,5))
assert all(pow(x,64,L)==pow(x,4,L) for x in (2,3,5))
assert all(pow(x,62,L)==pow(x,2,L) for x in (3,5))


def meet(x,y,m):
    g = gcd(x,y,m)
    return any(g%u==0 for u in (16,9,25)) or g>prod(p for p in (7,13) if x%p and y%p)


def four():
    signatures = list(profiles(P,C))
    assert len(signatures) == 198
    odd,even = defaultdict(set),defaultdict(set)
    signs = defaultdict(set)
    need = ({z for prof in signatures for z in prof[:3]},
            {z for prof in signatures for z in prof[3:]})
    for a,b,c in product(range(64),range(64),(1,7,13,91)):
        d = 3**a*5**b*c
        if sum(d%p==0 for p in P) not in (2,3):
            continue
        for i in range(64):
            if i:
                d *= 2
            if abs(centered(d,7))>2 or abs(centered(d,13))>3:
                continue
            for z in (d,-d):
                key = -z%C
                if key not in need[int(i>0)]:
                    continue
                (even if i else odd)[key].add(z%L)
                signs[z%L].add(1 if z>0 else -1)
    out = set()
    total = 0
    for codes in signatures:
        A = [odd[z] for z in codes[:3]]
        E = [even[z] for z in codes[3:]]
        if not all(A) or not all(E):
            continue
        total += 1
        for x,y,z,s in candidates(A,E,L):
            T = (x,y,z,x+s,y+s,z+s)
            if all(meet(u,v,L) for u,v in combinations(T,2)):
                out.add(tuple(sorted((centered(u,L),centered(u+s,L)) for u in T[:3])))
    assert total == 24 and len(out) == 5
    for R in out:
        assert all(signs[a%L] == {1 if a>0 else -1} for a,b in R)
        assert sum(a<0 for a,b in R) in (1,3)
    print("Packets 7,13   four odd labels   profiles 198,24,5   signs impossible")


def eight(return_rows=False):
    signs = {}
    modL = defaultdict(set)
    single = {3:set(), 5:set()}
    for a,b,c in product(range(124),range(124),(1,7,13,91)):
        d = 3**a*5**b*c
        F = [x for x in (3**a,5**b,gcd(c,7),gcd(c,13)) if x>1]
        if len(F)<2 or any(d%p and (centered(d,p)**2>p-3 or 2*d<=p*max(F)) for p in (7,13)):
            continue
        for s in (1,-1):
            x = s*d%W
            assert x not in signs or signs[x] == s
            signs[x] = s
            modL[x].add(s*d%L)
            for gamma in (3,5):
                M = 5**gamma
                r = isqrt(M+M//5-1)
                if b<=gamma and (a>=4 or (d>=M-r and abs(centered(d,M))<=r)):
                    single[gamma].add(x)

    out = set()
    A = [x for x in signs if x%3]
    B = [x for x in signs if x%5]
    rare = [x for x in A if x%5 and (1+x)%15==0]
    assert (len(signs),len(A),len(B),len(rare)) == (73974,406,484,1)
    for U,V in ((A,B),(rare,[x for x in signs if not x%15])):
        for x,y in product(U,V):
            z = (-1-x-y)%W
            if z not in signs or signs[x]+signs[y]+signs[z]!=-1:
                continue
            T = (x,y,z)
            if any(not meet(a,b,W) for a,b in combinations(T,2)):
                continue
            if any(sum(centered(d,p)**2 for d in T)>p-1 for p in (7,13)):
                continue
            out.add(tuple(sorted(T)))
    assert len(out) == 7
    pairs = set()
    for T in out:
        assert all(not set(T)<=choices for choices in single.values())
        y, = (u for u in T if u%7)
        z, = (u for u in T if u%13)
        assert y%13 == y%3 == 0 and y%5 != 1 and y%7 == 6
        assert y != z
        pairs.update(product(modL[y],modL[z]))
    assert len(pairs) == 7 and len({y for y,z in pairs}) == 5
    print("Packets 7,13   eight odd labels   triples 7   one 5-active per phase 0")
    return out if return_rows else pairs


def doubled_seven(pairs):
    E,F = set(),set()
    for i,a,b,c in product(range(2,64),range(62),range(62),(1,13)):
        if a==b==0 and c==1:
            continue
        d = 2**i*3**a*5**b*c%L
        if abs(centered(d,13))>3:
            continue
        for m,S in ((1,E),(2,F)):
            s = centered(-m*d,7)
            if abs(s)==1:
                S.add(s*d%L)
    assert (len(E),len(F)) == (14704,14714)
    for y,z in pairs:
        for u in E:
            v = (1-y-u)%L
            if v not in F:
                continue
            if gcd(y,u,v,3*5*13)!=1 or min(gcd(y,u,L),gcd(y,v,L))<4:
                continue
            if any(x%13 and gcd(x,z,L)<7 for x in (u,v)):
                continue
            r,s = centered(-u,13),centered(-v,13)
            if r+s==-1 and r*r+2*s*s<=11:
                raise AssertionError((y,z,u,v))
    print("Packets 7,13   doubled seven   fixed and moving 14704,14714   survivors 0")


def verify():
    four()
    doubled_seven(eight())


if __name__=='__main__':
    verify()

