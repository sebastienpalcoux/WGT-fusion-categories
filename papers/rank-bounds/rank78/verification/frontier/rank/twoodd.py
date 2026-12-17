"""Two simultaneous odd packets at seven and eleven, with arbitrary
exponents allowed at the other three primes."""
from collections import defaultdict
from itertools import combinations, product, permutations
from math import gcd, isqrt, prod
from pairs import centered

P = (3, 5, 7, 11)
C = prod(P)


def meets(x, y, L):
    """Joint gcd with two and any common packet primes."""
    # A saturated common valuation does not bound the true gcd above.
    c=gcd(x,y,L)
    return any(c%m==0 for m in (16,9,25)) or c>prod(p for p in (7,11) if x%p and y%p)


def eight():
    L = 9*25 * gcd(3**120-1, 5**120-1)
    assert L % C == 0
    for x in (3,5):assert (x**124-x**4)%L==0
    signs = {}
    for a,b,c in product(range(124),range(124),(1,7,11,77)):
        d = 3**a * 5**b * c
        factors = [x for x in (3**a,5**b,gcd(c,7),gcd(c,11)) if x>1]
        if len(factors)<2:
            continue
        if any(d%p and (centered(d,p)**2 > p-3 or 2*d <= p*max(factors))
               for p in (7,11)):
            continue
        for s in (1,-1):
            x = s*d%L
            assert x not in signs or signs[x]==s
            signs[x] = s
    out = set()
    A = [x for x in signs if x%3]
    B = [x for x in signs if x%5]
    for x,y in product(A,B):
        z = (-1-x-y)%L
        if z not in signs or signs[x]+signs[y]+signs[z]!=-1:
            continue
        T = x,y,z
        if any(not meets(a,b,L) for a,b in combinations(T,2)):
            continue
        if any(sum(centered(d,p)**2 for d in T) > p-1 for p in (7,11)):
            continue
        out.add(tuple(sorted(centered(d,L) for d in T)))
    assert out == {(-891,-55,945)}


def patterns(p):
    """Negative degree residues grouped by which positions contain p."""
    out = defaultdict(list)
    r = (p-1)//2 if p<7 else isqrt(p-3)
    for E in product(range(-r,r+1), repeat=3):
        A = tuple(centered(y+1-sum(E),p) for y in E)
        Z = A+E
        if p>=7:
            if sum(A)%2!=1 or sum(x*x for x in Z)>p-1:
                continue
        mask = sum((z==0)<<i for i,z in enumerate(Z))
        out[mask].append(Z)
    return out


def profiles(P=P,C=C):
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
                    if p>=7 and sum(x*x for x in z)==p-1:
                        # The six entries exhaust H_p. Require gcd one there.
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


def candidates(A,E,L):
    # Match the common shift between odd and even lists.
    cost,i,j,k = min((len(A[i])*len(E[i])*len(A[j]),i,j,k)
                     for i,j,k in permutations(range(3)))
    if cost < prod(map(len,A)):
        for x,e in product(A[i],E[i]):
            s = e-x
            for y in A[j]:
                if (y+s)%L not in E[j]:
                    continue
                z = (-1-2*s-x-y)%L
                if z in A[k] and (z+s)%L in E[k]:
                    yield x,y,z,s
    else:
        for x,y,z in product(*A):
            s = -(1+x+y+z)//2
            for t in (s,s+L//2):
                if (x+t)%L in E[0] and (y+t)%L in E[1] and (z+t)%L in E[2]:
                    yield x,y,z,t


def four():
    L = 16*9*25 * gcd(2**60-1, 3**60-1, 5**60-1)
    assert L%C == 0
    for x in (2,3,5):assert (x**64-x**4)%L==0
    signs = defaultdict(set)
    odd,even = defaultdict(set),defaultdict(set)
    for a,b,c in product(range(64),range(64),(1,7,11,77)):
        d = 3**a * 5**b * c
        if sum(d%p==0 for p in P) not in (2,3):
            continue
        for i in range(64):
            if i:
                d *= 2
            if abs(centered(d,7))>2 or abs(centered(d,11))>2:
                continue
            for z in (d,-d):
                (odd if i==0 else even)[-z%C].add(z%L)
                signs[z%L].add(1 if z>0 else -1)
    out = set()
    total = survivors = 0
    for codes in profiles():
        total += 1
        A = [odd[z] for z in codes[:3]]
        E = [even[z] for z in codes[3:]]
        if not all(A) or not all(E):
            continue
        survivors += 1
        for x,y,z,s in candidates(A,E,L):
            T = (x,y,z,x+s,y+s,z+s)
            if all(meets(u,v,L) for u,v in combinations(T,2)):
                out.add(tuple(sorted((centered(u,L),centered(u+s,L)) for u in T[:3])))
    assert (total,survivors)==(186,88)
    # The residue need not determine the degree. We require the
    # signs of the representatives to agree only on the surviving rows.
    for T in out:
        for a,b in T:
            for v in (a,b):
                assert signs[v%L]=={1 if v>0 else -1}
    # Degrees congruent to 21 have exact 3-part 3 and no factor 5.
    assert L % (9*5*7*11)==0
    assert out == {
        ((-385,-154), (-99,132), (21,252)),
        ((-385,-616), (21,-210), (825,594)),
        ((-231,-616), (175,-210), (825,440)),
        ((-231,-616), (55,-330), (945,560)),
        ((99,-1386), (945,-540), (1925,440))}


def verify():
    eight()
    four()
    print("Packets 7,11 in five primes   odd triple 1   six-term rows 5   survivors 0")


if __name__ == '__main__':
    verify()

