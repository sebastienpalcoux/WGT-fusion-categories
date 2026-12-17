"""Packets at 5 and 7, with unconstrained 2-, 3-, 11-powers."""
from collections import defaultdict
from itertools import combinations, product
from math import gcd, prod
from pairs import centered
from twoodd import candidates

P = (3,5,7,11)
C = prod(P)
Q = (5,7)
W = 9*11**2*gcd(3**120-1,11**120-1)
L = 16*9*11*gcd(2**60-1,3**60-1,11**60-1)


def meets(x,y,m):
    c = gcd(x,y,m)
    return any(c%u==0 for u in (16,9,11)) or c>prod(q for q in Q if x%q and y%q)


def eight():
    signs = {}
    for a,b,c in product(range(124),range(124),(1,5,7,35)):
        d = 3**a*11**b*c
        largest = max(3**a,11**b,gcd(c,5),gcd(c,7))
        if d==largest or any(d%q and 2*d<=q*largest for q in P):
            continue
        if any(centered(d,q)**2>q-3 for q in Q):
            continue
        for s in (1,-1):
            x = s*d%W
            assert x not in signs or signs[x]==s
            signs[x] = s
    A = [x for x in signs if x%3]
    B = [x for x in signs if x%11]
    out = set()
    for x,y in product(A,B):
        z = (-1-x-y)%W
        if z not in signs or signs[x]+signs[y]+signs[z]!=-1:
            continue
        T = x,y,z
        if any(not meets(a,b,W) for a,b in combinations(T,2)):
            continue
        if any(sum(centered(d,q)**2 for d in T)>q-1 for q in Q):
            continue
        out.add(tuple(sorted(centered(d,W) for d in T)))
    assert (len(signs),len(A),len(B))==(38010,404,362)
    assert out=={(-891,-55,945)}


def patterns(p):
    out = defaultdict(list)
    r = {3:1,5:1,7:2,11:5}[p]
    for E in product(range(-r,r+1),repeat=3):
        A = tuple(centered(y+1-sum(E),p) for y in E)
        Z = A+E
        if p in Q:
            if sum(A)%2!=1 or sum(x*x for x in Z)>p-1 or max(map(abs,Z))>r:
                continue
        mask = sum((z==0)<<i for i,z in enumerate(Z))
        out[mask].append(Z)
    return out


def profiles():
    data = [patterns(p) for p in P]
    S = [s for s in range(16) if s.bit_count() in (2,3)]
    for E in combinations(S,3):
        if any(x&y in (x,y) for x,y in combinations(E,2)):
            continue
        allowed = [[x for x in S if all(x&y for y in E) and
                    not x&E[(i+1)%3]&E[(i+2)%3]] for i in range(3)]
        for A in product(*allowed):
            if any(not x&y for x,y in combinations(A,2)):
                continue
            supports = A+E
            groups = []
            for j,p in enumerate(P):
                mask = sum(((s>>j)&1)<<i for i,s in enumerate(supports))
                rows = []
                for z in data[j][mask]:
                    if p in Q and sum(x*x for x in z)==p-1:
                        if any(all(s>>b&1 or not x for s,x in zip(supports,z))
                               for b in range(4)):
                            continue
                    rows.append(z)
                if not rows:
                    break
                groups.append(rows)
            if len(groups)==4:
                for Z in product(*groups):
                    yield [sum(u*(C//p)*pow(C//p,-1,p)
                               for u,p in zip(z,P))%C for z in zip(*Z)]


def four():
    B = list(profiles())
    signs = defaultdict(set)
    odd,even = defaultdict(set),defaultdict(set)
    need = ({z for row in B for z in row[:3]},{z for row in B for z in row[3:]})
    for a,b,c in product(range(64),range(64),(1,5,7,35)):
        d = 3**a*11**b*c
        if sum(d%p==0 for p in P) not in (2,3):
            continue
        largest = max(3**a,11**b,gcd(c,5),gcd(c,7))
        test = max(q for q in P if d%q)
        for i in range(64):
            if i:
                d *= 2
            if 2*d<=test*max(largest,2**i):
                continue
            for z in (d,-d):
                key = -z%C
                if key not in need[int(i>0)]:
                    continue
                (odd if i==0 else even)[key].add(z%L)
                signs[z%L].add(1 if z>0 else -1)
    out = set()
    count = 0
    for row in B:
        A = [odd[z] for z in row[:3]]
        E = [even[z] for z in row[3:]]
        if not all(A) or not all(E):
            continue
        count += 1
        for x,y,z,s in candidates(A,E,L):
            T = (x,y,z,x+s,y+s,z+s)
            if all(meets(u,v,L) for u,v in combinations(T,2)):
                out.add(tuple(sorted((centered(u,L),centered(u+s,L)) for u in T[:3])))
    assert (len(B),count)==(1370,13)
    assert out=={((-231,-616),(55,-330),(945,560))}
    for row in out:
        assert all(signs[x%L]=={1 if x>0 else -1} for x,y in row)
        assert sum(x<0 for x,y in row)==1


def verify():
    assert W%C == L%C == 0
    assert all(pow(x,124,W)==pow(x,4,W) for x in (3,11))
    assert all(pow(x,64,L)==pow(x,4,L) for x in (2,3,11))
    eight()
    four()
    print("Packets 5,7 with arbitrary eleven   triples 1   profiles 1370,13,1   survivors 0")


if __name__=='__main__':
    verify()
