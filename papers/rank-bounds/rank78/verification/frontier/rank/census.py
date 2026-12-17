"""Reproduce the square part of the rank bound.

Run python3 census.py with Python 3.10+, g++ and the GMP C++ development files.
All numerical tests use integers or fractions. Compilation and run files
are confined to a temporary directory.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import chain, combinations, product
from math import prod, gcd
from pathlib import Path
import subprocess
import tempfile

from residues import verify
import metric
import pairs
import more
import fourpack
import tight13
import seventight
import doubled
import single
import double7
import eleven
import twoodd
import eights
import higher
import packet13
import fourjoint
import pair13
import pair11
import four17
import fourdoubled
import freesingle
import doublerow
import singlefive
import twopacket4
import seven3shape
import joint
import two11
import sparse13four
import cube
import five1113
import edge513
import joint1113
import fourpairs
import mixed5
import mixed711
import joint713
import sparse7four
import single13small
import fourisolated
import largeshift
import sparse11four
import single7paired
import two17
import rectpair
import all13
import sparse7six
import sev17three
import single5p7
import h5small4
import sq7zero
import bigone
import singlepq
import three71113
import pairedcrt
import sparse7pair11
import sparse13six
import repeat711
import repeat713
import single13one
import seventri
import paired713crt
import sparse5four
import one713
import repeat711b
import pairedcrt73
import paired6crt
import paired57
import double7strong
import paired6more
import four17m4
import mixed713six
import mixpair13
import fourmix74
import smallten74
import fourrepeat74
import four132
import runcrt74
import q2374
import q71174
import q711m2
import one71174
import kern7general
import triple1113
import mixed5711last
import packet23
import single713
import principal7mix
import run513
import repeat717
import pairsfast
import mixed717
import small513
import runcrt75
import eight1317
import single75
import seven3universal
import two75
import four75
import quartets357
import seven2exact
import except75
import smallten75
import sevenm6
import q2375
import seven71175
import h7odd75
import single175711
import oddfour75
import h11c75
import dual75
import five1117
import mixdouble75
import mixtransfer75
import mix6sparse75
import double71175
import small517
import m6runs
import triple713
import singleshort75
import new_profiles
import late79
import mix2379
import fourend79
import low79
import joined713
import quad79
import single79
import mix1979
import mix71179
import mixsparse79
import mix4low79
import mix6r79
import dense579
import quadpair79
import quad579
import eights79
import odd51379
import large479
import double479
import signed479
import mfour79
import low71379
import joint679
import sat479
import mix679
import six79
import smallm79
import eleven78
import four78
import fusion57q
import fusion717
import fusion71923
import h7q78
import height78
import jointlow78
import lowcost78
import quad78
import quadprime78
import quadseven78
import smallm78
import eights78
import threeq78
import sign7q78
import oddbig78
import doublebig78
import power478
import mfour78
import mix71378
import mix71178
import means78
import powers78
import power6x78
import packet1378
import mix6r78
import six78
import extsix78
import crt6r78
import sixpairs78
import check711, moment711
import eights77
import allpacket77
import both71377
import four77
import iso77
import lowcrt77
import midmom77
import mixedsmall77
import packets51777
import qmom77
import single77
import smallm77
import twoq77
import four6r77
import mixed6r77
import six77
import mixfour77
import double71377
import odd111377
import tri7q
import odd5q77
import power477
import mixtriple77
import mixsparse77
import mix711high77
import mix711first77
import release
import highq76
import smallm76
import middle76
import odd713
import packets517
import bundle6check
import mix71376
import mixedfour76
import packetmix76
import mixtrans76
import unit71113
import mixedtight
import mixsparse476
import mixed754
import first732
import pairgrid76
import m6runs76
import mixed71176
import q23double76
import sevenm676
import sparse76
import mixsparse76
import mixother76
import mixhub76
import pairsfast76
import mixedshape76

FLAGS = ('-O3',)
pure_caps = Counter()
uncapped79=[]

RANK = 78
HERE = Path(__file__).resolve().parent


def subsets(items):
    items = tuple(items)
    return chain.from_iterable(combinations(items, i) for i in range(len(items)+1))


def supports():
    odd = [p for p in range(3, RANK+1, 2) if all(p % d for d in range(2, p))]
    for k in range(3, len(odd)+2):
        if 1 + sum(p-1 for p in odd[:k-1]) > RANK:
            return
        for s in combinations(odd, k-1):
            if 1 + sum(p-1 for p in s) <= RANK:
                yield (2, *s)


def activities(s):
    # Enumerate all antichains of nonsingleton maximal supports.
    pool = [e for e in subsets(s) if len(e) >= 2 and
            prod(e) + sum(p-1 for p in s[1:] if p not in e) <= RANK]

    def build(first, rank, family):
        used = set(chain.from_iterable(family))
        if rank + sum(p-1 for p in s[1:] if p not in used) > RANK:
            return
        yield family
        for i in range(first, len(pool)):
            e = pool[i]
            if any(set(e) <= set(f) or set(f) <= set(e) for f in family):
                continue
            yield from build(i+1, rank+prod(e), family+(e,))
    yield from build(0, 0, ())


# All input weights have a common exact denominator, chosen once.
SCALE = prod(p**6 for p in range(2,98) if all(p%t for t in range(2,p)))


@cache
def weight(b):
    assert SCALE % (b*b)==0
    return SCALE//(b*b)


def merge(a, b):
    # Lists are requirements on the same pool of positions.
    length = max(len(a), len(b))
    return [max(x, y) for x, y in zip(sorted(a, reverse=True)+[0]*(length-len(a)),
                                      sorted(b, reverse=True)+[0]*(length-len(b)))]


def budget(s, family, J, m, dense):
    k = len(s)
    used = set(chain.from_iterable(family))
    if k == 4 and len(J) >= 2 and max(J) >= 2*min(J):
        return False
    if m*weight(4) + sum(j*(SCALE//p) for p, j in J.items()) >= SCALE:
        return False
    # First the vacuum, fours and prime packets. The displayed numbers
    # are lower bounds on denominators, including the vacuum denominator.
    m_min = prod(p if p in J or (p in used and p >= 5 and k >= 4)
                 else p*p for p in s)
    bounds = [m_min]+[4]*m
    for p, j in J.items():
        bounds += [p]*(p*j)
    for p in s[1:]:
        if p not in used and p not in J:
            bounds += [p*p]*((p-1)*(p if p in dense else 1))
    # A second weight bound treats sixes and their companions at
    # an average of 1/64. Reserve active positions at primes >=5
    # and the two extra hits omitting odd primes when m >= 5.
    bound8 = bounds.copy()
    if m == 6 and k <= 5:
        if k == 4 and s == (2,3,5,7) and J == {7:1}:
            bound8 += [35*8]*7
        else:
            bound8 += [24]*3+[40]*3
    elif m == 8 and k == 6:
        bound8 += [20]*4+[40]*2
        isolated = [p for p in s if p>=5 and p not in used and p not in dense]
        if len(isolated)>=4:
            sparse=[p for p in isolated if p not in J]
            if not sparse:
                return False
            q=min(sparse)
            bound8 += [q*q]*(q-1)
    elif m == 4:
        bound8 += [20]*3
    elif m >= 5:
        nsmall = 5 if k == 6 and m == 6 else 4 if m==8 else 2
        bound8 += [20]*nsmall
    elif k == 4 and m >= 2:
        bound8 += [20]*3
    both23={p for p in s if p>=5 and (2,p) in family and (3,p) in family and
            sum(p in e for e in family)==2}
    saving23=sum(2*(p-1)*(3*weight(8)-weight(2*p)-weight(3*p)-weight(6*p)) for p in both23)
    for e in family:
        if not both23.isdisjoint(e):
            continue
        count = prod(e)-prod(t for t in e if t <= 3)
        if len(e) == 2 and e[0] == 2 and e[1] >= 5 and sum(e[1] in f for f in family) == 1:
            count = max(count, 4*(e[1]-1))
        if len(e) == 2 and e[0] == 3 and sum(e[1] in f for f in family) == 1:
            count = 9*(e[1]-1)
        bound8 += [prod(e)]*count
    if len(bound8) > RANK or sum(map(weight, bound8))+(RANK-len(bound8))*weight(8) < SCALE+saving23:
        return False
    for e in family:
        count = prod(e)-1
        if len(e) == 2 and e[0] == 2 and sum(e[1] in f for f in family) == 1:
            count = max(count, 4*(e[1]-1))
        if len(e) == 2 and e[0] == 3 and sum(e[1] in f for f in family) == 1:
            count = 9*(e[1]-1)
        bounds += [prod(e)]*count
    # All of the following further positions are inactive.
    neutral = []
    for p, j in J.items():
        b = (4 if p == 5 else 2)*p
        count = 4 if p == 5 or j > 1 else 3
        local = [b]*count
        if k == 4:
            local = [max(b, p*t) for t in s if t != p]+[b]*(count-3)
        neutral = merge(neutral, local)
    if k == 4 and len(J) >= 2:
        pairs = {p*t for p in J for t in s if p != t}
        neutral = merge(neutral, list(pairs))
    base = 6 if any(2 in e and 3 in e for e in family) else 8
    if not J and len(used) < k:
        neutral = [base]*3
    bounds += neutral
    return len(bounds) <= RANK and sum(map(weight, bounds))+(RANK-len(bounds))*weight(base) >= SCALE


def crt(values):
    modulus = prod(values)
    return sum(y*(modulus//p)*pow(modulus//p, -1, p)
               for p, y in values.items()) % modulus


@cache
def progression(generator, base, step, modulus):
    # The generator is a unit. Its initial residue therefore recurs.
    start = pow(generator, base, modulus)
    x, n = start, base
    output = []
    while True:
        output.append((x, n))
        n += step
        x = pow(generator, n, modulus)
        if x == start:
            return tuple(output)


@cache
def residues(modulus, factors):
    if not factors:
        return frozenset((1,))
    prev = residues(modulus, factors[:-1])
    return frozenset(x*y % modulus for x in prev for y, n in factors[-1])


def restrictions(s, family, J, m, dense, sparse):
    """CRT restrictions, retaining only coordinatewise lower bounds."""
    k = len(s)
    checked = set(J) | (sparse if k < 6 else set())
    modulus = prod(checked)
    lo = {}
    progs = {}
    for p in s:
        covered = any(p in e for e in family)
        dyadic = any(2 in e and p in e for e in family)
        lower = 1
        if p <= 3 or k == 3 or not covered or (dyadic and k == 4 and m):
            lower = 2
        if p in sparse or (p == 2 and m >= 5):
            lower = 3
        if p in J:
            lower = 1
        step = 2 if p in sparse else 1
        if p in J:
            step = 0
        lo[p] = lower
        if checked:
            generator = crt({q: 1 if p == q else p for q in checked})
            progs[p] = progression(generator, lower, step, modulus)
    if not checked:
        return list(lo.values()), [1]*k
    count = 1 + m + sum(prod(e)-1 for e in family)
    for p in s[1:]:
        if not any(p in e for e in family):
            count += J[p]*p if p in J else (p-1)*(p if p in dense else 1)
    slack = RANK - count - 3
    if slack < 0:
        return None
    options = [range(1, min(p, 2+slack//(p-1))) if p in sparse and p in checked
               else (J.get(p, 1),) for p in s]
    allowed = residues(modulus, tuple(sorted(progs.values())))
    targets = set()
    minimum = [RANK]*k
    for digit in product(*options):
        if sum((p-1)*(d-1) for p, d in zip(s, digit) if p in sparse) > slack:
            continue
        t = crt({p: pow(d, -1, p) for p, d in zip(s, digit) if p in checked})
        matches = {t, -t % modulus} & allowed
        if matches:
            targets.update(matches)
            minimum = list(map(min, minimum, digit))
    if not targets:
        return None
    for p in s:
        factors = tuple(sorted(progs[q] for q in s if q != p))
        other = residues(modulus, factors)
        lo[p] = next(n for x, n in progs[p]
                     if any(t*pow(x, -1, modulus) % modulus in other for t in targets))
    return list(lo.values()), minimum


def lifts(base, q, sign):
    if q == 0:
        yield 0, 0
        return
    # Successive digits of -sign/base in base q^2. The extra leading
    # base-q digit has to vanish at the chosen valuation of M.
    total, power, length = 0, 1, 0
    while True:
        top = power*q*q
        total += (-sign*pow(base, -1, top) % top)//power
        if total >= q:
            return
        length += 1
        if -sign*pow(base, -1, top*q) % (top*q) < top:
            yield 2*length+1, total
        power = top


@cache
def finite_lifts(packets, q):
    P = prod(p for p, j in packets)
    result = []
    for a, b, sign in product(range(2, 17), range(2, 11), (-1, 1)):
        base = P*2**a*3**b
        for z, cost in lifts(base, q, sign):
            M = base*(q**z)
            if all((M//p*j + sign) % p == 0 for p, j in packets):
                result.append((a, b, z, cost))
    return tuple(result)


def expand(s, family, J, m, dense, sparse, low, digit):
    for row in expand_cases(s, family, J, m, dense, sparse, low, digit):
        if s == (2,3,5,7) and (m==3 or (m == 4 and
                ((J.get(5)==1 and 7 in sparse) or (J.get(7)==1 and 5 in sparse)))):
            # In this case only, low[0] is exact on every job.
            for a in range(row[0],4):
                if not row[-1] or a==row[0]:
                    yield (a,*row[1:])
        else:
            yield row


def expand_cases(s, family, J, m, dense, sparse, low, digit):
    if s==(2,3,5,7,11,13) and J=={5:1,7:1,11:1,13:1}:
        yield (15,21,*low[2:],*digit,0)
        yield (51,9,*low[2:],*digit,0)
        return
    # Optional exact lifting in two small coordinates, with an explicit
    # remaining region. The binary flag says these exponents are exact.
    if s == (2,3,5,7,11) and J == {5:1,7:1,11:2}:
        yield (60,4,*low[2:],*digit,0)
        yield (10,31,*low[2:],*digit,0)
        return
    if s==(2,3,5,7,11,17) and J=={5:1,7:1,11:1,17:1}:
        yield (7,71,*low[2:],*digit,0)
        yield (31,7,*low[2:],*digit,0)
        return
    others = [p for p in s[2:] if p not in J]
    if s[1] != 3 or not J or len(others) > 1 or not set(others) <= sparse:
        yield (*low, *digit, 0)
        return
    q = others[0] if others else 0
    U,V=17,11
    if RANK<=74 and m==6 and s==(2,3,5,7,13) and J=={7:1,13:1} and sparse=={5}:
        U,V=80,80
    if (RANK<=74 or (RANK==75 and m==4)) and len(family)==1 and (2,3) in family:
        if s==(2,3,5,7,11) and m==4 and J=={5:1,7:1} and sparse=={11}:
            U,V=61,51
        if s==(2,3,5,7) and m==2 and J=={5:1} and sparse=={7}:
            U,V=25,25
        if s==(2,3,5,7,11) and m==4 and J in ({7:1,11:1},{7:2,11:1}) and sparse=={5}:
            U,V=(42,33) if J[7]==1 else (32,29)
    yield (max(U, low[0]), *low[1:], *digit, 0)
    yield (low[0], max(V, low[1]), *low[2:], *digit, 0)
    for a, b, z, cost in finite_lifts(tuple(J.items()), q):
        exps = [a, b]+[z if p == q else 1 for p in s[2:]]
        if any(x > y for x, y in zip(low, exps)):
            continue
        if q and sum(p*j for p, j in J.items())+(q-1)*cost+m+1 > RANK:
            continue
        charges = [cost if p == q else val for p, val in zip(s, digit)]
        yield (*exps, *charges, 1)


def profiles():
    for s in supports():
        k = len(s)
        max_m = 0 if k==3 else 6 if RANK<=75 or k<=5 else 8
        for family in activities(s):
            occupied = set(chain.from_iterable(family))
            isolated = [p for p in s[1:] if p not in occupied]
            def choices(p):
                if p == 3 or k == 3:
                    return [0]
                return [0]+[j for j in range(1, min(RANK//p, (p-1)//3)+1)
                            if (p-1) % j == 0]
            for indices in product(*(choices(p) for p in isolated)):
                J = {p: j for p, j in zip(isolated, indices) if j}
                if k == 4 and s[:3] == (2,3,7) and s[3] in (11,13) and s[3] in J and J.get(7) == 2:
                    continue
                if s==(2,3,5,7) and J.get(7)==2:
                    continue
                if s == (2, 3, 5, 7) and 5 in J and 7 in J:
                    continue
                if (k == 5 and s[:4] == (2,3,5,7) and
                        ((s[4] in (11,13,17,19) and J == {5:1,7:2,s[4]:1}) or
                         (s[4] == 11 and J == {5:1,7:2,11:2}))):
                    continue
                if (k==5 and s[:4]==(2,3,5,7) and s[4] in (23,31)
                        and J=={5:1,7:2,s[4]:1}):
                    continue
                if RANK<=74 and s==(2,3,5,7,17) and J=={5:1,7:1,17:1}:
                    continue
                used = (1 + sum(prod(e)-1 for e in family) +
                        sum(p*j if j else p-1 for p, j in zip(isolated, indices)))
                if used > RANK:
                    continue
                free = {p for p in isolated if p >= 5 and p not in J}
                for dense in subsets(sorted(free)):
                    sparse = free - set(dense)
                    left = RANK - used - sum((p-1)**2 for p in dense)
                    for m in range(min(left, max_m)+1):
                        if k >= 6 and m == 8 and (
                                5 in J or any(4*j >= p for p,j in J.items()) or
                                (k==6 and s[:5] == (2,3,5,7,11) and s[5] in (13,17,19) and
                                 {7,11,s[5]} <= J.keys())):
                            continue
                        if m == 8 and s == (2,3,5,7,11,13) and len(J.keys() & {7,11,13})>=2:
                            continue
                        if RANK<=73 and (
                                (m in (1,2) and s==(2,3,5,7,13) and J=={5:1,7:1} and 13 in sparse) or
                                (m==4 and s==(2,3,5,7,11) and J=={5:1,7:2} and 11 in sparse)):
                            continue
                        if m==2 and (
                                (s==(2,3,5,7,11) and J=={5:1,7:1,11:2} and RANK<=74) or
                                (s==(2,3,5,7,13) and J=={5:1,7:1,13:1} and RANK<=73)):
                            continue
                        if (m==6 and s==(2,3,5,7,13) and J in ({5:1,7:1},{5:1,7:2})
                                and 13 in sparse and RANK<=90):
                            continue
                        if (m>=3 and k==5 and s[:4]==(2,3,5,7) and s[4] in (23,31)
                                and J=={5:1,7:1,s[4]:1}):
                            continue
                        if (m<=4 and s==(2,3,5,7,11) and J in ({7:1},{7:2}) and
                                11 in sparse and (2,5) in family and sum(5 in e for e in family)==1
                                and RANK<=74):
                            continue
                        if ((m<=4 or m==6) and s in ((2,3,5,7,11),(2,3,5,7,13)) and
                                J in ({7:1},{7:2}) and s[-1] in sparse and (2,5) in family and
                                (3,5) in family and RANK<=74):
                            continue
                        if ((m<=4 or m==6) and s==(2,3,5,7,13) and
                                J in ({7:1,13:1},{7:2,13:1}) and (2,5) in family and
                                (3,5) in family and RANK<=74):
                            continue
                        if (m<=4 and s in ((2,3,5,7,11),(2,3,5,7,13)) and
                                J=={5:1,s[4]:1} and (2,7) in family and
                                sum(7 in e for e in family)==1 and RANK<=74):
                            continue
                        if m >= 3 and s == (2,3,5,7,11) and J == {5:1,7:1,11:2}:
                            continue
                        if m == 6 and s == (2,3,5,7,11) and ((7 in J and 11 in J) or
                                                                     (5 in J and 7 in J)):
                            continue
                        if m == 6 and s == (2,3,5,7,13) and J.get(7)==2 and 13 in J:
                            continue
                        if m >= 3 and k == 4 and s[1:3] == (3,7) and s[3] in (11,13) and J.get(7)==1 and s[3] in J:
                            continue
                        if (m == 6 and s == (2,3,5,7,11) and J == {5:1,11:1} and
                                (2,7) in family and sum(7 in e for e in family)==1 and RANK <= 73):
                            continue
                        if (m == 6 and s in ((2,3,5,7,11),(2,3,5,7,13)) and J in ({7:1},{7:2}) and s[4] in free and
                                (2,5) in family and sum(5 in e for e in family)==1 and RANK <= 74):
                            continue
                        if (m == 6 and k == 5 and s[:3] == (2,3,5) and set(J)==set(s[2:]) and
                                s[4] in largeshift.FAMILIES.get(s[3],())):
                            continue
                        if m == 6 and s == (2,3,7,11,13) and J in (
                                {7:2,11:1,13:1},{7:1,11:1,13:1}):
                            continue
                        if (m==6 and k==4 and s[:2]==(2,3) and s[2] in (5,7) and
                                s[2] in sparse and s[3] in (7,11,13,17,19,23) and s[3] in J):
                            continue
                        if s==(2,3,5,7) and 5 in J and (
                                7 in sparse or m==3 or
                                (m==4 and (2,7) in family and
                                 sum(7 in e for e in family)==1 and RANK<=74)):
                            continue
                        if m == 6 and k == 4 and 5 in J:
                            continue
                        if m in (5,7):
                            continue
                        if (m == 6 and k == 4 and s[1:3] == (3,7) and s[3] in (11,13)
                                and J in ({7:1, s[3]:1},{7:2, s[3]:1})):
                            continue
                        if k == 6 and (m == 7 or (m == 8 and 5 in J)):
                            continue
                        if (m == 6 and ((s == (2,3,5,7,11) and J == {5:1,7:1,11:2}) or
                                        (s == (2,3,5,7,13) and J == {5:1,7:1,13:1}))):
                            continue
                        if (m == 6 and s == (2,3,5,7,17) and J in
                                ({5:1,7:1,17:1},{5:1,7:2,17:1})):
                            continue
                        if (m >= 3 and s[:4] == (2,3,5,7) and k == 5 and s[4] in (17,19)
                                and J == {5:1,7:1,s[4]:1}):
                            continue
                        if (m <= 4 and s == (2,3,5,7,11) and J in ({7:1,11:1},{7:2,11:1}) and
                                5 in occupied and RANK <= 71):
                            continue
                        if (m == 6 and s == (2,3,5,7,13) and J == {7:1,13:1} and
                                (2,5) in family and sum(5 in e for e in family)==1 and RANK <= 74):
                            continue
                        if m >= 3 and s == (2,3,5,11,13) and J == {5:1,11:1,13:1}:
                            continue
                        if m == 6 and s == (2,3,5,11,13) and set(J) == {5,11,13}:
                            continue
                        if s == (2,3,5,7,11,13) and J == {5:1,7:2,11:1,13:1}:
                            continue
                        if (RANK<=75 and m==6 and s==(2,3,5,7,17)
                                and J in ({7:1,17:1},{7:2,17:1})
                                and (2,5) in family and (3,5) not in family):
                            continue
                        if m == 6 and s == (2,3,5,7,11,17) and J == {5:1,7:1,11:1,17:1}:
                            continue
                        if m >= 3 and s == (2,3,5,7,11,13) and J == {5:1,7:1,11:1,13:1}:
                            continue
                        if m == 6 and s == (2,3,5,7,13) and J.get(5)==J.get(7)==1 and 13 in J:
                            continue
                        if s==(2,3,5,7,13) and set(J)=={5,7,13} and (J[7]==2 or m>=3):
                            continue
                        if (s==(2,3,5,7,13) and m==6 and 7 in sparse
                                and J in ({5:1,13:1},{5:1,13:3})):
                            continue
                        if (s==(2,3,5,7) and m==4 and J=={5:1} and
                                (2,7) in family and sum(7 in e for e in family)==1 and RANK<=72):
                            continue
                        if (m==6 and k==4 and any((p*q-1)*(p*q+1)%r
                                for p,q in combinations(J,2) for r in s[1:] if r not in (p,q))):
                            continue
                        if (m==6 and k==4 and s[1]==3 and s[3] in J and
                                ((s[2]==5 and s[3] in (11,17,19,23)) or
                                 (s[2]==7 and s[3] in (19,23)) or
                                 (s[2:]==(5,13) and RANK<=74))):
                            continue
                        if (s==(2,3,5,7) and J=={7:1} and (2,5) in family and
                                ((m<=1 and RANK<=75) or (m==2 and RANK<=74))):
                            continue
                        if (s==(2,3,5,7) and J=={7:1} and (2,5) in family and RANK<=72
                                and m in (2,4)):
                            continue
                        if (s==(2,3,5,7,11,13) and J=={7:1,11:1,13:1}
                                and m==6 and (2,5) in family and (3,5) not in family and RANK<=74):
                            continue
                        if (s==(2,3,5,7,11,17) and m>=3 and J in (
                                {5:1,7:1,11:1,17:1},{5:1,7:2,11:1,17:1})):
                            continue
                        if (s==(2,3,5,11,13) and m==4 and J=={5:1,11:1}
                                and 13 in sparse and RANK<=73):
                            continue
                        if (s==(2,3,5,7,11) and m<=4 and J in ({7:1,11:1},{7:2,11:1})
                                and 5 in set(chain.from_iterable(family)) and RANK<=(73 if m==4 else 76)):
                            continue
                        if (k==6 and s[:4]==(2,3,5,7) and s[4:] in paired6more.PAIRS
                                and m==6 and J in ({5:1,7:1},{5:1,7:2}) and sparse==set(s[4:])
                                and s[-1]>=17 and RANK<=74):
                            continue
                        if (s==(2,3,5,11,19) and m==6 and J=={5:1,11:1,19:1}):
                            continue
                        if (s==(2,3,5,7,13) and m<=4 and J in ({7:1,13:1},{7:2,13:1})
                                and (2,5) in family and sum(5 in e for e in family)==1 and RANK<=73):
                            continue
                        if (s==(2,3,5,7,13) and m==6 and J=={5:1,13:1} and (2,7) in family
                                and sum(7 in e for e in family)==1 and RANK<=74):
                            continue
                        if (RANK<=73 and s==(2,3,5,7) and m==4 and
                                ((J=={7:1} and (2,5) in family) or
                                 (J=={5:1} and (2,7) in family and sum(7 in e for e in family)==1))):
                            continue
                        if (RANK<=75 and s==(2,3,5,7,11,13) and m==2 and
                                J=={5:1,7:1,11:1,13:1}):
                            continue
                        if (s==(2,3,5,7,11,13) and m==6 and J=={5:1,7:1,11:1,13:2}):
                            continue
                        if (s==(2,3,5,7) and m==2 and 7 in J and
                                (2,5) in family and RANK<=73):
                            continue
                        if (s==(2,3,5,7,11,13) and m==6 and J=={7:2,11:1,13:1}
                                and (2,5) in family and (3,5) not in family and RANK<=74):
                            continue
                        if (RANK<=74 and m==4 and (2,5) in family and
                                s in ((2,3,5,7),(2,3,5,11)) and J=={s[3]:1}):
                            continue
                        if (RANK<=75 and m==4 and s==(2,3,5,7,11,17) and
                                J=={5:1,7:2,11:1} and sparse=={17}):
                            continue
                        if (k==5 and RANK<=80 and m==6 and s[:4]==(2,3,7,11)
                                and J in ({7:1,11:1},{7:2,11:1},{7:1,11:2},{7:2,11:2})
                                and sparse=={s[-1]}):
                            continue
                        if (s==(2,3,5,7,13) and J=={5:1,7:1,13:1}
                                and m in (0,2) and RANK<=75):
                            continue
                        if (RANK<=74 and m==6 and
                                s==(2,3,5,7,11) and J=={5:1,11:1} and sparse=={7}):
                            continue
                        if (RANK<=73 and m==6 and (
                                (s==(2,3,5,7,11) and J=={5:1,11:1} and sparse=={7}) or
                                (s==(2,3,5,7,11,13) and J=={5:1,11:1} and sparse=={7,13}) or
                                (s==(2,3,5,7,11,17) and J=={5:1,11:1,17:1} and sparse=={7}))):
                            continue
                        if (m==6 and k==6 and s[:3]==(2,3,5) and 5 in J and
                                max(J.values())==1 and (set(J)|sparse)==set(s[2:])):
                            room=(Fraction(6,16)+sum(Fraction(1,p) for p in J)+
                                sum(Fraction(1,p**3) for p in sparse)+
                                Fraction(RANK-7-sum(s[2:]),64)-1+Fraction(1,10**8))
                            if room<=Fraction(1359,10000):continue
                        if (s==(2,3,5,7,11,23) and m==6 and
                                J=={5:1,7:1,11:1,23:1}):
                            continue
                        if (m==1 and (
                                (s==(2,3,5,7,11) and J=={5:1,7:1,11:2}) or
                                (s==(2,3,5,7,13) and J=={5:1,7:1,13:1}))):
                            continue
                        if (m in (1,3,4) and s==(2,3,7,11,13) and J=={7:2,11:1,13:1}):
                            continue
                        if k==4 and m==6 and (
                                (s[1:]==(3,11,13) and {11,13} <= J.keys()) or
                                (s[1:]==(5,7,13) and {7,13} <= J.keys()) or
                                (s[1:]==(7,11,13) and {7,11} <= J.keys()) or
                                (s[1:]==(3,11,17) and J.get(11)==J.get(17)==1)):
                            continue
                        if k==4 and J.get(7)==2 and any(
                                (u,q) in kern7general.PAIRS for q in J if q!=7
                                for u in s[1:] if u not in (7,q)):
                            continue
                        if s==(2,3,5,11,13) and J=={5:1,11:2,13:1} and m not in (0,2):
                            continue
                        double7 = s == (2,3,5,7) and J == {7:2}
                        if double7 and (m >= 3 or (RANK <= 72 and (2,5) in family)):
                            continue
                        if (s == (2,3,5,7) and m in (3,4) and J == {7:1} and
                                (2,5) in family and RANK <= 83-3*m):
                            continue
                        seven = s == (2,3,5,7) and m == 6 and J == {7:1}
                        if seven and (5 in sparse or RANK <= 74):
                            continue
                        if not budget(s, family, J, m, dense):
                            continue
                        data = restrictions(s, family, J, m, dense, sparse)
                        if not data:
                            continue
                        head = (RANK, m, k, *s, len(family), *map(prod, family),
                                *(J.get(p, 0) for p in s), prod(dense))
                        for tail in expand(s, family, J, m, dense, sparse, *data):
                            # The sparse gcd argument may increase the
                            # lower bound on the count, even when the
                            # leading coefficient alone is one.
                            tail = list(tail)
                            if (RANK<=74 and m==6 and s==(2,3,5,7,11,17) and
                                    J=={5:1,11:1,17:1} and sparse=={7} and
                                    (tail[0]>=17 or tail[1]>=11)):
                                continue
                            if (s==(2,3,5,7) and RANK<=74 and m==4 and J=={7:1} and
                                    (2,5) in family):
                                if sum(5 in e for e in family)>1:continue
                                assert not tail[-1] and tail[0]==2
                                tail[2]=max(tail[2],3)
                                for alpha in (2,3):
                                    tail[0]=alpha
                                    yield (*head,*tail)
                                continue
                            if (s[1]==3 and 11 in sparse and set(s[2:])==set(J)|{11}
                                    and any(c%prod(J)==0 for c in (35,65,95))):
                                idx=k+s.index(11)
                                tail[idx]=max(tail[idx],2)
                            if m == 6 and s == (2,3,5,7):
                                for p in sparse:
                                    i=k+s.index(p)
                                    tail[i]=max(2,tail[i])
                            if (m == 6 and s == (2,3,5,7,13) and 5 in sparse and
                                    7 in J and 13 in J):
                                tail[k+2] = max(2,tail[k+2])
                            if m and s == (2,3,5,7,13) and J == {5:1,7:2} and 13 in sparse:
                                tail[k+4] = max(2,tail[k+4])
                            if m in (3,4) and s == (2,3,5,7,13) and J == {5:1,13:1} and 7 in sparse:
                                tail[k+3] = max(2,tail[k+3])
                            if (m in (3,4) and s == (2,3,5,7,11,13) and J == {5:1,7:2,11:1}
                                    and 13 in sparse):
                                tail[k+5] = max(2,tail[k+5])
                            if (m in (3,4) and s == (2,3,5,7,11,13) and J == {5:1,7:1,11:1}
                                    and 13 in sparse):
                                tail[k+5] = max(2,tail[k+5])
                            if (m in (3,4) and s == (2,3,5,7,11,13) and J in ({5:1,7:1,13:1},{5:1,7:2,13:1})
                                    and 11 in sparse):
                                tail[k+4] = max(2,tail[k+4])
                            if (m == 6 and s == (2,3,5,7,11,13) and J == {7:2,11:1,13:1}
                                    and 5 in sparse):
                                tail[k+2] = max(2,tail[k+2])
                            if m == 6 and k == 5 and s[1] == 3 and len(J) == 2 and 5 in J:
                                for p in sparse:
                                    if p>=11 and max(J) in (11,13,17,19):
                                        i=k+s.index(p)
                                        tail[i]=max(2,tail[i])
                            if m == 6 and s == (2,3,5,7,11,13) and set(J) == {5,11,13} and 7 in sparse:
                                tail[k+3] = max(2,tail[k+3])
                            if s==(2,3,5,7) and 5 in J and 7 in sparse:
                                if tail[-1] and tail[0]<5:
                                    continue
                                tail[0]=max(tail[0],5)
                                tail[k+3]=max(2,tail[k+3])
                            if m and s==(2,3,5,7) and J.get(7)==1 and 5 in sparse:
                                if m==4 and tail[0]==3 and tail[1]>=3:
                                    continue
                                tail[k+2]=max(2,tail[k+2])
                            if (m and k==4 and s[:2]==(2,3) and s[2] in (5,7) and s[2] in J and
                                    s[3] in (11,13,17,19,23,29,31) and s[3] in sparse):
                                tail[k+3]=max(2,tail[k+3])
                            if k == 4 and m >= 3 and s[1] == 3 and len(J) == 1:
                                for p in sparse:
                                    if 2*min(J) <= p*p:
                                        i = k+s.index(p)
                                        tail[i] = max(2, tail[i])
                            if k == 5 and m >= 3 and s[1] == 3 and set(J) == {5,7}:
                                for p in sparse:
                                    if 70 <= p*p and (m == 6 or p in (11,13,17,19,23,29,31)):
                                        i = k+s.index(p)
                                        tail[i] = max(2, tail[i])
                            if m == 6:
                                for p in sparse:
                                    if (k == 5 and p == 7 and s[:4] == (2,3,5,7) and
                                            s[4] in (11,13,17,19) and set(J) == {5,s[4]}) or (
                                            s == (2,3,5,7,11,13) and p in (11,13) and
                                            set(J) == {5,7,143//p}):
                                        i = k+s.index(p)
                                        tail[i] = max(2,tail[i])
                            if (m == 6 and k == 6 and s[:4] == (2,3,5,7) and
                                    len(J)==3 and 5 in J and 7 in J and max(J) in (11,13,17,19)):
                                for p in sparse:
                                    if p >= 11:
                                        q=max(J)
                                        if p*p>=70*q or (p<=31 and p**3>=70*q):
                                            i=k+s.index(p)
                                            tail[i]=max(2,tail[i])
                            if double7:
                                if 5 in sparse:
                                    tail[k+2]=max(2,tail[k+2])
                                tail[0] = max(3,tail[0])
                                tail[1] = max(5,tail[1])
                                tail[2] = max(3,tail[2])
                            if seven:
                                tail[1], tail[2] = max(5,tail[1]), max(4,tail[2])
                            if (m in (4,6) and s==(2,3,5,7,13) and J in ({7:1,13:1},{7:2,13:1})
                                    and 5 in sparse and RANK<=75):
                                tail[k+2]=max(tail[k+2],2)
                            if (m==6 and any(
                                    RANK<=(75 if q==13 else 74) and
                                    s==tuple(sorted((2,3,5,7,q,t))) and J=={5:1,q:1} and sparse=={7,t}
                                    for q,t in ((11,13),(13,11),(11,17)))):
                                continue
                            if (s==(2,3,5,7,11,13) and RANK<=75):
                                if (m==6 and (tail[0]>=17 or tail[1]>=11) and
                                        ((J=={7:2,11:1,13:1} and sparse=={5}) or
                                         (J=={5:1,11:1,13:1} and sparse=={7}))):
                                    continue
                                if (m==4 and RANK<=75 and J=={5:1,11:1,13:1}
                                        and sparse=={7} and tail[1]>=11):
                                    assert not tail[-1]
                                    if max(tail[0],tail[1])<110:
                                        for idx in (0,1):
                                            copy=tail.copy()
                                            copy[idx]=110
                                            yield (*head,*copy)
                                        continue
                            if (s==(2,3,5,7) and RANK<=74 and J=={7:1} and sparse=={5}
                                    and m in (2,3) and tail[1]>=11):
                                assert not tail[-1]
                                if tail[0]>=9:continue
                                tail[1]=max(121,tail[1])
                            if (k==6 and s[:4]==(2,3,5,7) and s[4:] in paired6more.PAIRS
                                    and J in ({5:1,7:1},{5:1,7:2}) and sparse==set(s[4:])
                                    and (m<=4 or (m==6 and s[-1]>=17)) and RANK<=75
                                    and tail[0]<61 and tail[1]<51):
                                assert not tail[-1]
                                for idx,bound in ((0,61),(1,51)):
                                    copy=tail.copy()
                                    copy[idx]=bound
                                    yield (*head,*copy)
                                continue
                            if (RANK<=75 and family==((2,3),) and m==4 and s==(2,3,5,7) and
                                    not J and sparse=={5,7}):
                                assert not tail[-1] and tail[0]==tail[1]==2 and tail[6:8]==[1,1]
                                for digits in ((1,1),(1,2),(2,1)):
                                    for idx,bound in ((0,31),(1,21)):
                                        if digits==(1,1) and idx==0:continue
                                        copy=tail.copy()
                                        copy[idx]=bound
                                        copy[6:8]=digits
                                        yield (*head,*copy)
                                continue
                            if (RANK==74 and family==((2,3),) and m==6 and s==(2,3,5,11) and
                                    not J and sparse=={5,11}):
                                assert not tail[-1] and tail[6:8]==[1,1]
                                tail[6]=2
                            if (m==4 and s==(2,3,5,7) and not J and sparse=={5,7}
                                    and RANK<=75 and tail[0]<31 and tail[1]<21):
                                assert not tail[-1]
                                for idx,bound in ((0,31),(1,21)):
                                    copy=tail.copy()
                                    copy[idx]=bound
                                    yield (*head,*copy)
                                continue
                            if (m==4 and s==(2,3,5,7,13) and J=={5:1}
                                    and sparse=={7,13} and RANK<=75):
                                assert not tail[-1] and tail[0]<=3 and tail[1]<=4
                                for a,b,r7 in ((82,2,3),(2,82,7),(8,82,3)):
                                    copy=tail.copy()
                                    copy[0],copy[1],copy[3]=max(a,tail[0]),max(b,tail[1]),max(r7,tail[3])
                                    yield (*head,*copy)
                                continue
                            if (m==6 and RANK<=74 and (
                                    (s==(2,3,5,7,13) and J in ({7:1},{7:2}) and sparse=={5,13}) or
                                    (s==(2,3,5,7,17) and J=={5:1} and sparse=={7,17}))):
                                assert not tail[-1] and tail[0]<112 and tail[1]<112
                                if any(tail[k+s.index(p)]>1 for p in sparse):
                                    continue
                                for i in (0,1):
                                    copy=tail.copy()
                                    copy[0],copy[1]=max(4,copy[0]),max(2,copy[1])
                                    if J=={7:2}:
                                        copy[2]=max(9,copy[2])
                                        copy[4]=max(7,copy[4])
                                    copy[i]=112
                                    yield (*head,*copy)
                                continue
                            if (m==6 and s in ((2,3,5,7,11),(2,3,5,7,13)) and
                                    J in ({7:1},{7:2}) and sparse=={5,s[-1]} and RANK<=73):
                                assert not tail[-1]
                                if s[-1]==11:
                                    tail[k+2]=max(tail[k+2],2)
                                if tail[0]<31 and tail[1]<20:
                                    for idx,bound in ((0,31),(1,20)):
                                        copy=tail.copy()
                                        copy[idx]=bound
                                        yield (*head,*copy)
                                    continue
                            if m>=3 and s==(2,3,5,7,11) and J=={5:1,11:2} and 7 in sparse:
                                tail[k+3]=max(tail[k+3],2)
                            if (m == 8 and k == 6 and len(J)==2 and len(sparse)==2 and
                                    min(sparse)**3 > prod(J) and all(tail[k+s.index(p)]==1 for p in sparse)):
                                for p in sorted(sparse):
                                    copy=tail.copy()
                                    copy[k+s.index(p)]=2
                                    yield (*head, *copy)
                                continue
                            if (s == (2,3,5,7,11) and (J.keys() | sparse) == {5,7,11}
                                    and J.get(11)!=2):
                                # At least one of the three leading coefficients
                                # is a quadratic nonresidue at its prime.
                                choices5 = [(k+s.index(p),3 if p==7 else 2) for p in sorted(sparse)]
                                if all(tail[i]<minimum for i,minimum in choices5):
                                    for i,minimum in choices5:
                                        copy=tail.copy()
                                        copy[i]=minimum
                                        yield (*head,*copy)
                                    continue
                            if (m == 6 and ((s == (2,3,5,7,11,13) and J in ({5:1,7:1},{5:1,7:2})) or
                                            (s == (2,3,5,7,11,17) and J == {5:1,7:2})) and
                                    sparse == {11,s[-1]} and tail[k+4] == tail[k+5] == 1):
                                for index in (k+4,k+5):
                                    copy=tail.copy()
                                    copy[index]=2
                                    yield (*head, *copy)
                                continue
                            if (m == 6 and s == (2,3,5,7,13) and J == {5:1} and
                                    sparse == {7,s[-1]} and tail[k+3] == tail[k+4] == 1):
                                for index in (k+3,k+4):
                                    copy=tail.copy()
                                    copy[index]=2
                                    yield (*head, *copy)
                                continue
                            if (s==(2,3,5,7,13) and m==2 and J=={5:1,7:1} and
                                    13 in sparse and tail[0]<12 and tail[k+4]==1):
                                # c_a=1 forces alpha divisible by twelve.
                                if not tail[-1]:
                                    copy=tail.copy()
                                    copy[0]=12
                                    yield (*head,*copy)
                                tail[k+4]=2
                            if (m==6 and s==(2,3,5,7,11,13) and J=={7:1,11:1,13:1}
                                    and 5 in sparse and tail[k+2]==1):
                                if RANK>75 and not tail[-1]:
                                    copy=tail.copy()
                                    copy[0],copy[1]=max(copy[0],5),max(copy[1],55)
                                    yield (*head,*copy)
                                tail[k+2]=2
                            yield (*head, *tail)


def pure_bound(row):
    r,m,k=row[:3]
    s=row[3:3+k]
    nxt=3+k
    edges=row[nxt+1:nxt+1+row[nxt]]
    nxt+=1+row[nxt]
    j=row[nxt:nxt+k]
    nxt+=k
    dense=row[nxt]
    low=row[nxt+1:nxt+1+k]
    h=row[nxt+k+1:nxt+1+2*k]
    assert nxt+2+2*k==len(row)
    sparse=[(i,p) for i,p in enumerate(s) if p>=5 and not j[i] and dense%p and all(e%p for e in edges)]
    if not sparse:return True
    lower=prod(p**min(e,3) for p,e in zip(s,low))
    bounds=[lower]+[4]*m
    for i,p in enumerate(s):
        if j[i]:bounds.extend([p]*(p*j[i]))
        if dense%p==0 and p>=5:bounds.extend([p*p]*(p*(p-1)))
    if m==6 and k<=5:bounds.extend([24]*3+[40]*3)
    elif m==6 and k>=6:bounds.extend([20]*3+[40]*2)
    elif m==4:bounds.extend([20]*3)
    elif m==8:bounds.extend([20]*4)
    for i,p in sparse:bounds.extend([p*p]*((p-1)*h[i]+1))
    rest=r-len(bounds)
    excess=sum(map(weight,bounds))+rest*weight(8)-SCALE
    if rest<0 or excess<0:return False
    for i,p in sparse:
        # If the first pure power cannot supply the extra position,
        # at least ceil(p^2*(1-(p+1)/(p^2-2))) larger pure
        # inactive positions of denominator at least p^3 are needed.
        need=p*p-(p*p*(p+1))//(p*p-2)
        if k==5 and s[1]==3:
            # Additional pure powers spend at least w_8 - w_(p^2) each.
            cap=(p-1)*h[i]+1+min(rest,excess//(weight(8)-weight(p*p)))
            if cap>p*p-3:
                assert late79.theorem(late79.Profile(row))
                uncapped79.append((row,p,cap))
            pure_caps[p]=max(pure_caps[p],cap)
        assert need>=19
        assert rest<need-1 or excess<weight(p*p)+(need-1)*weight(8)-need*weight(p**3),row
    return True



def jobs():
    for row in profiles():
        if pure_bound(row):
            yield row


def sweep(executable, cases, cutoff, old, pending):
    """Continue exactly the prefix intervals left open at the last cutoff."""
    with tempfile.TemporaryFile(mode='w+t') as data, tempfile.TemporaryFile(mode='w+t') as out:
        for key, row in cases:
            print(key, *row, file=data)
            if old:
                branches = pending[key]
                print(len(branches), file=data)
                data.writelines(branches)
        data.seek(0)
        subprocess.run([executable, str(cutoff), str(old), 'prefixes'],
                       stdin=data, stdout=out, check=True)
        out.seek(0)
        again = {}
        visited = 0
        for key, row in cases:
            branches = []
            while True:
                line = out.readline()
                if not line.startswith('P '):
                    break
                marker, job, suffix = line.split(' ', 2)
                assert int(job) == key
                branches.append(suffix)
            number, nodes, leaves, unresolved = map(int, line.split())
            assert number == key and leaves == 0, (line, row)
            assert len(branches) == unresolved
            if branches:
                again[key] = branches
            visited += nodes
        assert not out.read()
    return again, visited


def needs_wide(row, cutoff):
    k = row[2]
    primes = row[3:3+k]
    ne = row[3+k]
    first = 4+k+ne
    L = 1
    for p, j in zip(primes, row[first:first+k]):
        power = p
        if not j:
            while power*p <= cutoff:
                power *= p
            # At small cutoffs the C++ routine may also use cubic
            # unconditional lower bounds on sparse primes.
            power = max(power, p**3)
        L *= power
    return L >= 2**59



def fingerprint():
    from hashlib import sha256
    sig = sha256(repr(FLAGS).encode())
    for path in sorted([*HERE.glob('*.cpp'), *HERE.glob('*.py')]):
        sig.update(path.name.encode())
        sig.update(path.read_bytes())
    return sig.hexdigest()


def replay(cases):
    """Each job is independent, including its entire sequence of cutoffs.

    By default ignore every old run. An optional --checkpoint PATH retains
    completed jobs in PATH, checked against exact source and job digests.
    Use an empty directory for a fresh verification. Skip old results only
    when resuming your own trusted local calculation, never for verification.
    """
    import argparse
    import json
    from hashlib import sha256

    parser = argparse.ArgumentParser()
    parser.add_argument('--checkpoint', type=Path)
    args = parser.parse_args()
    saved = args.checkpoint
    if saved:
        saved.mkdir(parents=True,exist_ok=True)
        root = saved / fingerprint()
        root.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as folder:
        fast = Path(folder)/'search'
        wide = Path(folder)/'wide'
        compiler = ['g++', '-std=c++17', *FLAGS, str(HERE/'search.cpp')]
        subprocess.run(compiler+['-o', str(fast)], check=True)
        subprocess.run(compiler+['-DWIDE', '-lgmpxx', '-lgmp', '-o', str(wide)], check=True)
        for large in (True, False):
            active = [(key,row) for key,row in cases if (row[2]>=6)==large]
            totals = {}
            for key,row in active:
                stages = []
                previous = 0
                pending = {}
                file = root / (str(key)+'.json') if saved else None
                if file and file.exists():
                    data = json.loads(file.read_text())
                    assert data['row']==list(row)
                    assert data['key']==key and data['closed']
                    stages = data['stages']
                    assert stages and stages[-1][3]==0
                    assert data['digest']==sha256(repr((key,row,stages)).encode()).hexdigest()
                else:
                    if saved:
                        print('Job', key, *row, file=__import__('sys').stderr, flush=True)
                    cuts = ((300,8000,45000,350000,3000000,30000000,300000000) if large
                            else (3000,28000,80000,350000,3000000,30000000,300000000))
                    for cutoff in cuts:
                        big = cutoff > 30000000 or needs_wide(row,cutoff)
                        pending,nodes = sweep(wide if big else fast, [(key,row)],
                                              cutoff, previous, pending)
                        remaining = sum(map(len,pending.values()))
                        stages.append([cutoff,int(big),nodes,remaining])
                        if saved and (remaining or nodes>50000):
                            print('Stage',key,*stages[-1],file=__import__('sys').stderr,flush=True)
                        if not pending:
                            break
                        previous = cutoff
                    if pending:
                        for prefix in pending[key]:
                            print('Interval',key,row,prefix,flush=True)
                        raise AssertionError(('open intervals',key,row,stages))
                    if file:
                        data = dict(key=key,row=row,stages=stages,closed=True,
                                    digest=sha256(repr((key,row,stages)).encode()).hexdigest())
                        temp = file.with_suffix('.tmp')
                        temp.write_text(json.dumps(data)+'\n')
                        temp.replace(file)
                for cutoff,big,nodes,remaining in stages:
                    values = totals.setdefault(cutoff,[0]*5)
                    for pos,n in enumerate((1,big,nodes,remaining,int(remaining>0))):
                        values[pos]+=n
            for cutoff,(jobs_done,wide_jobs,visits,intervals,again) in sorted(totals.items()):
                print(f'cutoff {cutoff:9d}   jobs {jobs_done:5d}   GMP {wide_jobs:3d}'
                      f'   nodes {visits:10d}   intervals {intervals:9d}'
                      f'   rerun {again:4d}', flush=True)
            if totals:
                assert totals[max(totals)][3:]==[0,0]



def main():
    assert __debug__, 'Assertions must be enabled'
    verify()
    metric.verify()
    pairs.verify()
    more.verify()
    fourpack.verify()
    tight13.verify()
    seventight.verify()
    doubled.verify()
    single.verify()
    double7.verify()
    eleven.verify()
    twoodd.verify()
    eights.verify()
    higher.verify()
    packet13.verify()
    fourjoint.verify()
    pair13.verify()
    pair11.verify()
    four17.verify()
    fourdoubled.verify()
    freesingle.verify()
    doublerow.verify()
    singlefive.verify()
    twopacket4.verify()
    seven3shape.verify()
    joint.verify()
    two11.verify()
    sparse13four.verify()
    cube.verify()
    quartets = five1113.verify()
    new_profiles.verify1113(*quartets)
    middle76.verify(*quartets)
    edge513.verify()
    joint1113.verify()
    fourpairs.verify()
    mixed5.verify()
    mixed711.verify()
    joint713.verify()
    sparse7four.verify()
    single13small.verify()
    fourisolated.verify()
    largeshift.verify()
    sparse11four.verify()
    single7paired.verify()
    two17.verify()
    rectpair.verify()
    all13.verify()
    sparse7six.verify()
    sev17three.verify()
    single5p7.verify()
    h5small4.verify()
    sq7zero.verify()
    bigone.verify()
    singlepq.verify()
    three71113.verify()
    pairedcrt.verify()
    sparse7pair11.verify()
    sparse13six.verify()
    repeat711.verify()
    repeat713.verify()
    single13one.verify()
    seventri.verify()
    paired713crt.verify()
    sparse5four.verify()
    one713.verify()
    repeat711b.verify()
    pairedcrt73.verify()
    paired6crt.verify()
    paired57.verify()
    double7strong.verify()
    paired6more.verify()
    four17m4.verify()
    mixed713six.verify()
    mixpair13.verify()
    fourmix74.verify()
    smallten74.verify()
    fourrepeat74.verify()
    four132.verify()
    runcrt74.verify()
    q2374.verify()
    q71174.verify()
    q711m2.verify()
    one71174.verify()
    kern7general.verify()
    triple1113.verify()
    mixed5711last.verify()
    packet23.verify()
    single713.verify()
    principal7mix.verify()
    run513.verify()
    repeat717.verify()
    pairsfast.verify()
    mixed717.verify()
    small513.verify()
    runcrt75.verify()
    eight1317.verify()
    single75.verify()
    seven3universal.verify()
    two75.verify()
    four75.verify()
    quartets357.verify(FLAGS)
    seven2exact.verify()
    except75.verify()
    smallten75.verify()
    sevenm6.verify()
    q2375.verify()
    seven71175.verify()
    h7odd75.verify()
    single175711.verify()
    oddfour75.verify()
    h11c75.verify()
    dual75.verify()
    five1117.verify()
    mixdouble75.verify()
    mixtransfer75.verify()
    singleshort75.verify()
    print("Six fours with mixed five and sparse seven", *mix6sparse75.verify())
    double71175.verify()
    small517.verify()
    m6runs.verify()
    triple713.verify()
    new_profiles.verify_bounds()
    highq76.verify()
    smallm76.verify()
    odd713.verify()
    packets517.verify()
    bundle6check.verify()
    mix71376.verify()
    mixedfour76.verify()
    packetmix76.verify()
    mixtrans76.verify()
    unit71113.verify()
    mixedtight.verify()
    mixsparse476.verify()
    mixed754.verify()
    first732.verify()
    pairgrid76.verify()
    m6runs76.verify()
    mixed71176.verify()
    q23double76.verify()
    sevenm676.verify()
    sparse76.verify()
    mixsparse76.verify()
    mixother76.verify()
    mixhub76.verify()
    pairsfast76.verify()
    mixedshape76.verify()
    check711.check()
    moment711.main()
    eights77.verify()
    allpacket77.verify()
    both71377.verify()
    four77.verify()
    iso77.verify()
    lowcrt77.verify()
    midmom77.verify(*quartets)
    mixedsmall77.verify()
    packets51777.verify()
    qmom77.verify()
    single77.verify()
    smallm77.verify()
    twoq77.verify()
    four6r77.verify()
    mixed6r77.verify()
    six77.verify()
    mixfour77.verify()
    double71377.verify()
    odd111377.verify()
    tri7q.verify()
    odd5q77.verify()
    power477.verify()
    mixtriple77.verify()
    mixsparse77.verify()
    mix711high77.verify()
    mix711first77.verify()
    release.verify()
    late79.quaddual79.verify()
    late79.projection379.verify()
    mix2379.verify()
    fourend79.verify()
    low79.verify()
    joined713.main()
    quad79.verify()
    single79.initial()
    single79.project()
    single79.paired_five()
    single79.packet_seven()
    single79.slots()
    mix1979.verify()
    mix71179.verify()
    mixsparse79.verify()
    mix4low79.first()
    mix4low79.third()
    mix4low79.lifts()
    mix4low79.seven()
    mix6r79.verify()
    dense579.verify()
    quadpair79.verify()
    quad579.verify()
    eights79.verify()
    odd51379.verify()
    large479.verify()
    double479.verify()
    signed479.verify()
    mfour79.verify()
    low71379.verify()
    joint679.verify()
    sat479.verify()
    mix679.verify()
    six79.verify()
    smallm79.verify()
    eleven78.verify()
    four78.verify()
    fusion57q.verify()
    fusion717.verify()
    fusion71923.verify()
    h7q78.verify()
    height78.verify()
    jointlow78.verify()
    lowcost78.verify()
    quad78.verify()
    quadprime78.verify()
    quadseven78.verify()
    smallm78.verify()
    eights78.verify()
    threeq78.verify()
    sign7q78.verify()
    oddbig78.verify()
    doublebig78.verify()
    power478.verify()
    mfour78.verify()
    mix71378.verify()
    mix71178.verify()
    means78.verify()
    powers78.verify()
    power6x78.verify()
    packet1378.verify()
    mix6r78.verify()
    six78.verify()
    extsix78.verify()
    for i,data in enumerate(crt6r78.cases,1): crt6r78.check(i,*data)
    sixpairs78.verify()
    rows = list(jobs())
    print('Pure count upper bounds at five primes including three',sorted(pure_caps.items()))
    print('Preliminary profiles',len(rows),sorted(Counter(row[2] for row in rows).items()))
    groups,cases = late79.separate(rows)
    for name,indices in groups.items():
        print('Theorem sq:'+name, *indices)
    print('Jobs by number of distinct primes',
          sorted(Counter(row[2] for _, row in cases).items()), flush=True)
    replay(cases)
    print(f'No square dimension at rank <= {RANK}.')


if __name__ == '__main__':
    main()
