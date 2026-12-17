"""Support and residue tests for four pairs of degree M/4."""
from itertools import product, combinations
from math import gcd, prod
from collections import defaultdict
from pairs import centered

T = ((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))


def local(p,J):
    profiles = defaultdict(list)
    inv = pow(2,-1,p)
    for X in product(range(p),repeat=3):
        x = tuple(centered(u,p) for u in X)
        y = tuple(centered((1-sum(a*b for a,b in zip(x,t)))*inv,p) for t in T)
        if p in J and (sum(x)%2!=1 or sum(z*z for z in x+y)>p-1):
            continue
        m = sum((u==0)<<i for i,u in enumerate(x+y))
        a,b = (m&7).bit_count(),(m>>3).bit_count()
        if a>=2 or a==b==1:
            profiles[m].append(x+y)
    return profiles


def rows(P,J):
    W = prod(P)
    factors = [(W//p)*pow(W//p,-1,p)%W for p in P]
    M = [local(p,J) for p in P]
    rectangles = {m for m in range(128)
                  if (m&7).bit_count()==2 and (m>>3).bit_count()==2}
    # At most one prime fails to give a two-by-two rectangle.
    for extra in range(6):
        opts = [V.keys()-rectangles if i==extra else V.keys()&rectangles
                for i,V in enumerate(M)]
        for S in product(*opts):
            masks = tuple(sum(((m>>i)&1)<<j for j,m in enumerate(S))
                          for i in range(7))
            A,E = masks[:3],masks[3:]
            if A[0]>A[1] or A[1]>A[2]:
                continue
            if not all(x&y for x,y in combinations(A,2)):
                continue
            if not all(x&y for x,y in product(A,E)):
                continue
            if any(not y or y==31 for y in E):
                continue
            for values in product(*(m[s] for m,s in zip(M,S))):
                yield tuple(-sum(v*u for v,u in zip(V,factors))%W
                            for V in zip(*values))


def lists(P,n,J):
    W = prod(P)
    high=tuple(p for p in P[2:] if p not in J)
    C = prod(J)
    V=((3,2),(5,2))+tuple((p,1) for p in high)
    L = 16*9*25*prod(high)*gcd(*(x**n-1 for x in (2,3,5,*high)))
    assert L%W==0
    for x,a in ((2,4),)+V:
        assert (x**(n+a)-x**a)%L==0
    profiles = list(rows(P,J))
    assert L==6814407600
    odd = {1:defaultdict(set),-1:defaultdict(set)}
    even = defaultdict(set)

    from functools import cache
    @cache
    def odd_parts(m):
        values={gcd(m,C)}
        for r,a in V:
            if m%r:continue
            powers=set(pow(r,j,L) for j in range(1,n+a))
            values={v*u%L for u in powers for v in values}
        return values

    for x in {x for V in profiles for x in V[:3]}:
        for d in odd_parts(gcd(x,W)):
            for s in (-1,1):
                if s*d%W==x:
                    odd[s][x].add(s*d%L)
    for x in {x for V in profiles for x in V[3:]}:
        m = gcd(x,W)
        v = W//m
        by_power = defaultdict(list)
        for i in range(1,n+11):
            for s in (-1,1):
                t = s*2**i
                by_power[t%v].append(t%L)
        # In t*d=x mod W divide out m, then look up t mod v.
        powers = {u:by_power[(x//m)*pow(u,-1,v)%v]
                  for u in range(v) if gcd(u,v)==1}
        for d in odd_parts(gcd(x,W)):
            for t in powers[(d//m)%v]:
                even[x].add(t*d%L)

    cases = []
    for profile in profiles:
        B = [even[x] for x in profile[3:]]
        if all(B):
            for s in (-1,1):
                A = [odd[s][x] for x in profile[:3]]
                if all(A):
                    cases.append((A,B))
    return L,cases,len(profiles)


from eights import pairs

def check(J,nprofiles,ncases):
    P = (3,5,7,11,13)
    L,cases,n = lists(P,60,J)
    skip=(16,9,25)+tuple(p for p in P[2:] if p not in J)
    assert n==nprofiles and len(cases)==ncases
    for A,E in cases:
        def costs(i):
            j,k = (i+1)%3,(i+2)%3
            c = len(A[i])*min(len(E[0]),len(E[i+1]))*min(len(E[j+1]),len(E[k+1]))
            return c,i,j,k

        _,i,j,k = min(costs(i) for i in range(3))
        for x in A[i]:
            ab = pairs(-1-x,E[0],E[i+1],L)
            if not ab:
                continue
            cd = pairs(-1+x,E[j+1],E[k+1],L)
            for (e,f),(g,h) in product(ab,cd):
                y = (-1-e-g)%L
                z = (-1-e-h)%L
                if y not in A[j] or z not in A[k]:
                    continue
                U = x,y,z,e,f,g,h
                # Skip the gcd condition whenever the common
                # exponent reaches a truncation at any variable prime.
                if all(any(gcd(a,b,L)%u==0 for u in skip) or gcd(a,b,L)>prod(p for p in J if a%p and b%p)
                       for a,b in combinations(U,2)):
                    raise AssertionError(U)
    print("Eight fours, packets",J," profiles",nprofiles," lists",ncases," survivors 0")


def verify():
    check((7,11),1020,335)
    check((7,13),996,315)
    check((11,13),756,338)


if __name__=="__main__": verify()
