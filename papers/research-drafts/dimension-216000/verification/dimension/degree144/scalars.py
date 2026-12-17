"""Dyadic-active degrees and isolated lists with two scalar compressions."""
from collections import Counter
from functools import lru_cache
from itertools import product
from defect import active_degrees


def power_ratios(p):
    q = 35//p
    lists = [(h,z) for n,M,A,h,z in active_degrees(p) if all(x%q for x in h)]
    ratios = {b//a for h,z in lists for a,b in zip(h,z) if b}
    print('prime, power-of-two lists, ratios', p, len(lists), sorted(ratios))


def choices(m,t):
    k0 = (t*pow(m,-1,16))%16
    r = 16-k0
    bound = r*(m*k0-t)
    D = [d for d in range(2,44101) if 44100%d == 0 and
         sum(d%p == 0 for p in (3,5,7))>=2]
    A = []
    for d in D:
        g = d&-d
        for k in range(-11,12):
            if k%(2*g)!=g or (d-t*m*k)%(16*(d//g)):
                continue
            c = m*k*k-t*k*d
            if 0 < c <= bound:
                A.append((c,d,k))
    A.sort(reverse=True)

    @lru_cache(None)
    def feasible(i,b):
        if b == 0:
            return True
        if b < 0 or i == len(A):
            return False
        return feasible(i+1,b) or feasible(i,b-A[i][0])

    def choose(i,b):
        if b == 0:
            yield ()
        else:
            c,d,k = A[i]
            if feasible(i+1,b):
                yield from choose(i+1,b)
            if feasible(i,b-c):
                for L in choose(i,b-c):
                    yield ((d,k),)+L
    yield from choose(0,bound)


@lru_cache(None)
def weight(I,e,r):
    best = {0:0}
    for d,k in I:
        for x,w in list(best.items()):
            y = (x+d*k)%e
            best[y] = max(best.get(y,0),w+k*k)
    return best.get(r%e,0)


def isolated(m,t):
    k0 = (t*pow(m,-1,16))%16
    r = 16-k0
    N = [0]*4
    p = 5 if m%25 else 7
    assert m%(p*p)
    options = set()
    for L in choices(m,t):
        N[0] += 1
        for j,s in enumerate((3,5,7),1):
            B = tuple(x for x in L if x[0]%s)
            W = weight(B,s*s if m%(s*s) == 0 else s,r)
            if W == 0 or s == 3 and r*r > 11*W:
                break
            N[j] += 1
        else:
            options.add(tuple(x for x in L if x[0]%p))
    max_w = max((weight(B,p,r) for B in options),default=0)
    print(m,t,r,N,p,max_w)
    if (m,t) == (2205,-1):
        # Forced high at 60.  Record twice the entries of the orbit mean.
        candidates = set()
        for B in options:
            mult = Counter(B)
            for c in product(*(range(n+1) for n in mult.values())):
                I = tuple(pair for pair,n in zip(mult,c) for _ in range(n))
                w = sum(k*k for d,k in I)
                if (sum(d*k for d,k in I)-r)%5 or 24*(25+w)<800:
                    continue
                E = [[z for z in range(-5,6) if (z-4*d)%5 == 0] for d,k in I]
                for z in product(*E):
                    if sum(a*k for a,(d,k) in zip(z,I)) != -20:
                        continue
                    if sum(a*a for a in z)<=30:
                        candidates.add((I,z))
        print('high at 60',len(candidates))
        assert not candidates


if __name__ == '__main__':
    for p in (5,7):
        power_ratios(p)
    for m in (315,1575,2205):
        for t in (1,-1):
            isolated(m,t)

