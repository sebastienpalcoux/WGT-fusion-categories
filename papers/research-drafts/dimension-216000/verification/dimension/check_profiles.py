#!/usr/bin/env python3
"""Exact square-prime profiles in the ordinary and positive tables.

Python 3.9 or newer, standard library. The obstruction size is M = n^2 L in the
ordinary case and 2 n^2 L in the positive case, below 300,000^2. An orbit in the output is recorded as (d,h); if j>1
the moving orbit is listed first. All output is deterministic.
"""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod

LIMIT = 300000


def divisors(a):
    """All divisors, with no repeated square root."""
    for i in range(1, isqrt(a) + 1):
        if a % i == 0:
            yield i
            if i*i != a:
                yield a//i


def radical_sieve():
    support = [[] for _ in range(LIMIT)]
    for p in range(2, LIMIT):
        if not support[p]:
            for n in range(p, LIMIT, p):
                support[n].append(p)
    return support


primes = radical_sieve()


def dimensions():
    """Enumerate square-full Delta with at least four distinct primes."""
    for n in range(2, LIMIT):
        factors = primes[n]
        if len(factors) >= 4:
            for size in range(len(factors) + 1):
                for odd_exponents in combinations(factors, size):
                    L = prod(odd_exponents)
                    if n*n*L < LIMIT**2:
                        yield n, L


def fixed_orbits(p, options, cost, total, used):
    """Fill the fixed part of a profile by distinct degrees and multiplicities.

    Entries (d,h,w) have contribution hd and positive cost w=jh^2.
    'used' counts the distinct degrees selected, including the moving
    degree if present. Repetitions of it can only overcount this test.
    """
    if cost == 0:
        if total == 0 and used >= 3:
            yield ()
        return
    # The remaining summands are h*d. Their gcd must divide total.
    # Some option must have (signed contribution)/cost at least
    # total/cost, and some at most total/cost.
    if not options or total % gcd(*(d*h for d,h,w in options)):
        return
    if not any(cost*d*h >= total*w for d,h,w in options):
        return
    if not any(cost*d*h <= total*w for d,h,w in options):
        return
    for pos, (d, h, w) in enumerate(options):
        if used + len(options) - pos < 3:
            break
        tail = [(a, b, c) for a, b, c in options[pos + 1:]
                if 2*gcd(a, d) > p]
        for number in range(1, cost//w + 1):
            for rest in fixed_orbits(p, tail, cost - number*w,
                                     total - number*h*d, used + 1):
                yield ((d, h),)*number + rest


def profiles(n, p, cubes):
    # Every eligible degree has >=2 prime factors. An odd two-prime
    # support cannot contain an odd prime of exact exponent three.
    def eligible(a):
        s = primes[a]
        return (len(s) >= 2 and
                (len(s) != 2 or 2 in s or cubes.isdisjoint(s)))

    pool = sorted(d for d in divisors(n//p) if 2*d > p and eligible(d))

    def centered(i):
        return (i + p//2) % p - p//2

    def suitable(d):
        # Some other proper degree must avoid each prime dividing d.
        for t in primes[d]:
            a = d
            while a % t == 0:
                a //= t
            if 2*a <= p:
                return False
        return True

    proper = [d for d in pool if suitable(d)]
    if len(proper) < 3:
        return
    for B in pool[3:]:
        inverse = pow(B, -1, p)
        for j in (inverse, p - inverse):
            if j > p - 3 or (p - 1) % j:
                continue
            fixed = []
            moving = [(0, 0)] if j == 1 else []
            for d in proper:
                if d >= B:
                    break
                h = centered(-d)
                if j*h*h <= p - j and h*B % d == 0:
                    fixed.append((d, h, j*h*h))
                if j > 1:
                    h = centered(-j*d)
                    if h*h <= p - j and h*B % d == 0:
                        moving.append((d, h))
            if len(fixed) + (j>1) < 3:
                continue
            for a, h in moving:
                prefix = ((a, h),) if a else ()
                options = [(d, g, c) for d, g, c in fixed
                           if 2*gcd(a, d) > p]
                if gcd(a, *(d for d, _, _ in options)) != 1:
                    continue
                for suffix in fixed_orbits(p, options, p - j - h*h, 1 - a*h,
                                           len(prefix)):
                    orbits = prefix + suffix
                    if len({d for d, _ in orbits}) >= 3:
                        yield j, B, orbits



def v(d,t):
    e = 0
    while d % t == 0:
        e += 1
        d //= t
    return e


def orbit_sizes(j, orbits):
    return [j] + [1]*(len(orbits)-1)


def mixed(n, L, positive, p, j, B, orbits):
    """Witnesses in P_t for each t forced to mix with p."""
    D = n*n*L
    freq = Counter()
    for (d,h), m in zip(orbits, orbit_sizes(j, orbits)):
        freq[d] += m
    freq[B] = j   # the inactive orbit F

    def contact(x, d, t):
        g = gcd(x,d)
        if g == 1:
            return False
        if freq[d] == 1:
            R = p*t if (d//g) % t else p
            if 2*g <= R:
                return False
        return True

    for t in primes[n]:
        e = v(D,t)
        if t == p or (positive and t == 2) or 2*v(B,t) == e:
            continue
        upper = (e-2)//2
        if t == 2 and e % 2 == 0:
            upper -= 1
        common = 0
        for x in divisors(n//p):
            if len(primes[x]) < 2 or v(x,t) > upper:
                continue
            if all(contact(x,d,t) for d in freq):
                common = gcd(common,x)
                if common == 1:
                    break
        if common != 1:
            return False
    return True


def intersections(n, L, positive, p, j, B, orbits):
    """All principal intersections, with the fourth-power norm test."""
    D = n*n*L
    degrees = [d for d,h in orbits]
    sizes = orbit_sizes(j,orbits)
    freq = Counter()
    for d, m in zip(degrees,sizes):
        freq[d] += m
    pairs = [(i,a,gcd(d,u)) for i,d in enumerate(degrees)
             for a,u in enumerate(degrees[:i]) if d != u]

    def allowed(selected):
        for i,a,g in pairs:
            if freq[degrees[i]] != 1 and freq[degrees[a]] != 1:
                continue
            R = p
            for t, chosen in selected:
                if ((i in chosen and (degrees[a]//g) % t)
                        or (a in chosen and (degrees[i]//g) % t)):
                    R *= t
            if 2*g <= R:
                return False
        return True

    def choices(t):
        b = v(B,t)
        e = v(D,t)
        upper = (e-2)//2
        if not e%2 and ((t == 2 and not positive) or (t > 2 and e >= 6)):
            upper -= 1
        pool = [i for i,d in enumerate(degrees) if v(d,t) <= upper]
        for length in range(1,len(pool)+1):
            for I in combinations(pool,length):
                if (1-sum(degrees[i]*orbits[i][1] for i in I)) % t**b:
                    continue
                if t > 2 and e == 4:
                    H = [i for i in I if degrees[i] % t == 0]
                    if H and ((t-1) % sum(sizes[i] for i in H)
                              or len(set(degrees[i] for i in H)) > 1):
                        continue
                    if b == 2:
                        def norm(A):
                            return sum(sizes[i]*(j*orbits[i][1]//sizes[i])**2
                                       for i in A)
                        if t*norm(H) > j*j + norm(set(I)-set(H)):
                            continue
                yield (t,I)

    def extend(selected):
        if len(selected) == len(primes[B]):
            return True
        t = primes[B][len(selected)]
        for subset in choices(t):
            nxt = selected + [subset]
            if allowed(nxt) and extend(nxt):
                return True
        return False
    return extend([])


def main():
    counts = Counter()
    for n,L in dimensions():
        k = len(primes[n])
        thin = [p for p in primes[n] if n % (p*p)]
        squares = [p for p in thin if p != 2 and L % p]
        if not squares:
            continue
        counts["input",k] += 1
        if 3 in squares or (2 in thin and L % 2):
            continue
        counts["tested",k] += 1
        cubes = {p for p in thin if p > 2 and not L % p}
        found = {}
        for p in reversed(squares):
            found[p] = list(profiles(n,p,cubes))
            if not found[p]:
                break
        else:
            counts["profiles",k] += 1
            for positive in (False,True):
                D = n*n*L
                if positive and (n%2 or 2*D >= LIMIT**2):
                    continue
                if k <= 5 and v(D,2) == 3:
                    continue
                kind = "+" if positive else "O"
                survived = found.copy()
                for name,test in (("dimension",None), ("mix",mixed),
                                  ("intersection",intersections)):
                    if test is not None:
                        for p in squares:
                            survived[p] = [z for z in survived[p]
                                           if test(n,L,positive,p,*z)]
                            if not survived[p]:
                                break
                        if not all(survived.values()):
                            break
                    counts[kind+name,k] += 1
                else:
                    print(kind, "n =", n, "L =", L)
                    for p,options in sorted(survived.items()):
                        for j,B,orbits in options:
                            print("   p =", p, "j =", j, "B =", B, "orbits =", orbits)

    for stage in ("input","tested","profiles","Odimension","+dimension",
                  "Omix","+mix","Ointersection","+intersection"):
        print(stage,[counts[stage,k] for k in (4,5,6)])


if __name__ == "__main__":
    main()
