"""An odd valuation-two prime cannot have active degree B dividing 108000.

Standalone exact integer replay in Python 3.10 or later. No data files.
The only bound on the ambient dimension is v_p(Delta) = 2.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

CAP = 2**5 * 3**3 * 5**3
MAXIMUM = (2*3**3)**2
assert CAP == 108000


@lru_cache(None)
def divisors(a):
    out = []
    for k in range(1, isqrt(a)+1):
        if a % k == 0:
            out.append(k)
            if k*k != a:
                out.append(a//k)
    return tuple(sorted(out))


def power(d, t):
    u = 1
    while d % t == 0:
        d //= t
        u *= t
    return u


@lru_cache(None)
def remainder(d):
    """Delete the largest primary part."""
    return min((d//power(d,t) for t in divisors(d) if len(divisors(t)) == 2),
               default=0)


def terms(p, j, B, m):
    """One proper orbit, of size m. Return degree, h, cost."""
    for H in range(1, isqrt((p-j)*m//j)+1):
        for d in divisors(H*B):
            if d >= B:
                break
            for h in (-H, H):
                if (h+m*d) % p == 0 and 2*remainder(d) > p:
                    yield (d, h, j*h*h//m)


def append_fixed(p, prefix, pool, remaining, target):
    """Complete a list using a multiset of fixed orbits.

    The last constraint on target bounds the weighted average of h*d/cost.
    The gcd constraint applies to all degrees still available and the prefix.
    """
    if remaining == 0:
        if target == 0 and len({d for d,h in prefix}) >= 3:
            yield prefix
        return
    if not pool:
        return
    if gcd(*(d for d,h in prefix), *(d for d,h,w in pool)) != 1:
        return
    if target % gcd(*(h*d for d,h,w in pool)) != 0:
        return
    bounds = [remaining*h*d-target*w for d,h,w in pool]
    if min(bounds) > 0 or max(bounds) < 0:
        return
    for i,(d,h,w) in enumerate(pool):
        if w > remaining:
            continue
        # Repetition is allowed. Every individual d is already > p/2.
        tail = [z for z in pool[i:] if 2*gcd(z[0], d) > p]
        yield from append_fixed(p, prefix+((d,h),), tail,
                                remaining-w, target-h*d)


def profiles():
    for p in range(5, MAXIMUM):
        if len(divisors(p)) != 2:
            continue
        for B in divisors(CAP):
            if B % p == 0 or 2*B <= p:
                continue
            v = pow(B, -1, p)
            for j in (v, p-v):
                if j > p-3 or (p-1) % j:
                    continue
                fixed = sorted(terms(p, j, B, 1), reverse=True)
                if len(fixed) + int(j>1) < 3:
                    continue
                first = terms(p, j, B, j) if j > 1 else ((0,0,0),)
                for x,h,w in first:
                    prefix = ((x,h),) if j > 1 else ()
                    pool = [z for z in fixed if 2*gcd(x,z[0]) > p]
                    for orbits in append_fixed(p, prefix, pool, p-j-w, 1-x*h):
                        yield p, j, B, orbits


def intersection(p, j, B, orbits, t):
    """Use the full-height and fourth-power tests only if forced by mixing."""
    sizes = [j] + [1]*(len(orbits)-1)
    multiplicity = Counter()
    for (d,h),m in zip(orbits,sizes):
        multiplicity[d] += m
    full = any(d % t and c == 1 and 2*remainder(d) <= p*t
               for d,c in multiplicity.items())
    u = power(B,t)
    assert u > 1
    if full and any(power(d,t) > u for d,h in orbits):
        return False
    limit = u//t if u >= t**3 else u
    possible = [i for i,(d,h) in enumerate(orbits)
                if not full or power(d,t) < limit]

    def norm(I):
        return sum(sizes[i]*(j*orbits[i][1]//sizes[i])**2 for i in I)

    for length in range(1,len(possible)+1):
        for I in combinations(possible,length):
            if (sum(orbits[i][0]*orbits[i][1] for i in I)-1) % u:
                continue
            if full and u == t*t:
                high = [i for i in I if orbits[i][0] % t == 0]
                if high and (len({orbits[i][0] for i in high}) > 1 or
                             (t-1) % sum(sizes[i] for i in high)):
                    continue
                if t*norm(high) > j*j + norm(set(I)-set(high)):
                    continue
            return True
    return False


def main():
    tally = Counter()
    left = []
    for p,j,B,orbits in profiles():
        assert sum(d*h for d,h in orbits) == 1
        assert sum(h*h*(1 if i == 0 else j)
                   for i,(d,h) in enumerate(orbits)) == p-j
        assert all(2*gcd(a,b) > p for (a,h),(b,k) in combinations(orbits,2))
        tally[p,0] += 1
        if B % 3 == 0 and not intersection(p, j, B, orbits, 3):
            continue
        tally[p,1] += 1
        if B % 5 == 0 and not intersection(p, j, B, orbits, 5):
            continue
        tally[p,2] += 1
        left.append((p,j,B,orbits))
    print("Primes p with 5 <= p <",MAXIMUM,
          "tested",sum(len(divisors(p)) == 2 for p in range(5, MAXIMUM)))
    print("p, profiles, after three, after five")
    for p in sorted({q for q,i in tally}):
        print(p,*(tally[p,i] for i in range(3)))
    print("Profiles for the two direct contradictions in the proof")
    for profile in left:
        print(profile)
    assert sum(tally[p,0] for p in range(5,MAXIMUM)) == 25
    assert left == [
        (7,1,36000,((1000,1),(288,-1),(288,-1),(288,-1),(225,-1),(90,1))),
        (17,1,108000,((6000,1),(1125,-3),(800,-1),(800,-1),(800,-1),(800,-1),
                      (288,1),(288,1)))
    ]


if __name__ == "__main__":
    main()
