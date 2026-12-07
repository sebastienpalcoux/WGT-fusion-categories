"""Audit the raw census in rank45.zip. Run with Python 3.10+ and SymPy.

python rank45_independent_audit.py /path/to/rank45.zip
The producer and its assigned witness labels are not used. The script
reconstructs Section 7's tests from each raw multiset, in printed order.
"""
import argparse
from collections import Counter
from functools import lru_cache
import gzip
from io import BytesIO
from itertools import combinations_with_replacement, product
import json
from math import gcd, isqrt, lcm, prod
from zipfile import ZipFile

from sympy import divisors, factorint


@lru_cache(maxsize=None)
def decomposition(dimension):
    primes = factorint(dimension)
    squarefree = prod(int(p) for p, e in primes.items() if e % 2)
    return tuple(sorted(map(int, primes))), squarefree, isqrt(dimension // squarefree)


def principal_candidates(count, dimension, p):
    possible = set()
    for y in count:
        f = dimension // y**2
        if f % p:
            continue
        for x, m in count.items():
            if x % p:
                g = gcd(x, y)
                if g == 1 or p >= 2*m*g or m*(x//g)**2 >= f:
                    break
        else:
            possible.add(y)
    return possible


def obstruction(degrees, dimension, primes, q, root):
    count = Counter(degrees[1:])
    for p in primes:
        available = sum(m*x*x for x, m in count.items() if (dimension//(x*x)) % p == 0)
        if 2*p*min(count)*available < (p-1)*dimension:
            return 'mass', p

    for p in primes:
        possible = principal_candidates(count, dimension, p)
        if gcd(*possible) != 1:
            return 'principal gcd', (p, gcd(*possible))

    def isolated(d):
        return 2*d not in count and (d % 2 or d//2 not in count)

    if q in (2, 3, 5):
        for p in primes:
            if p != q and root % p == 0:
                d = root // p
                if d in count and (q == 2 or isolated(d)):
                    if gcd(*(x for x in count if x % p)) != 1:
                        return 'effective gcd', (q, p)

    if q % 3 == 0:
        for d, m in count.items():
            if (root//d) % 3 and isolated(d) and m % 3:
                return 'ternary triples', (q, d)

    n = root // 5
    assert q == 1 and root % 5 == 0 and root % 25 != 0 and root % 81 == 0
    assert count[n] == 5
    proper = sorted(x for x in count if x % 5 and x != n)
    assert len(proper) == 4 and all(count[x] == 1 and x % 5 in (1, 4) for x in proper)
    allowed = principal_candidates(count, dimension, 3)
    signed = [x if x % 5 == 1 else -x for x in proper if x in allowed]
    modulus = 1
    while (dimension//n) % (modulus*3) == 0:
        modulus *= 3
    assert all((1 + sum(e*x for e,x in zip(mask,signed))) % modulus
               for mask in product((0,1), repeat=len(signed)))
    return 'four-column trace', (tuple(proper), tuple(signed), modulus)


@lru_cache(maxsize=None)
def divisor_pairs(prefix_lcm, primes):
    eligible = [int(d) for d in divisors(prefix_lcm) if sum(d % p == 0 for p in primes) >= 2]
    return [(d, e, 1 + d*d + e*e) for d, e in combinations_with_replacement(eligible, 2)]


def enumerate_tails(state):
    prefix_lcm, residual, last, primes = state
    low = max(last, isqrt(prefix_lcm**2 // residual) + 1)
    high = isqrt((73 * prefix_lcm**2) // (36 * residual))
    found = set()
    for d, e, energy in divisor_pairs(prefix_lcm, primes):
        quotient, remainder = divmod(energy, residual)
        scale = isqrt(quotient)
        if remainder or scale**2 != quotient or gcd(scale, 10*d*e) != 1:
            continue
        if set(factorint(scale * prefix_lcm)) != set(primes):
            continue
        b = scale * (prefix_lcm // e)
        if low <= b <= high:
            found.add((b, scale, d, e))
    return found


def test_vacuum_trace(count, dimension, primes):
    # This relaxation independently chooses 0,...,m_y labels of each eligible degree.
    for p in primes:
        possible = principal_candidates(count, dimension, p)
        modulus = 1
        while dimension % (modulus*p) == 0:
            modulus *= p
        residues = {0}
        for y in sorted(possible, key=lambda y: -gcd(y*y, modulus)):
            residues = {(a + j*y*y) % modulus for a in residues for j in range(count[y]+1)}
            if modulus-1 in residues:
                break
        if modulus-1 not in residues:
            return True
    return False



def check_rank39_parent(degrees):
    """Enumerate the four-slot parent using the unpruned integer recurrence."""
    original_root = isqrt(sum(x*x for x in degrees))
    denominators = sorted(original_root//x for x in degrees[1:])
    prefix = tuple(denominators[:-4])
    scale = lcm(*prefix)
    energy = scale**2 - sum((scale//b)**2 for b in prefix)
    reasons = Counter()
    original_occurrences = 0

    def visit(path, scale, energy, slots):
        nonlocal original_occurrences
        square = scale**2
        low = max(path[-1], isqrt(square//energy) + 1)
        high = isqrt((36*slots + 1)*square//(36*energy))
        for b in range(low, high + 1):
            common = gcd(scale, b)
            if slots > 1:
                step = b//common
                visit(path + (b,), scale*step, energy*step**2 - (scale//common)**2, slots - 1)
                continue

            # At the final step E' = 1 exactly when E b^2 - L^2 = gcd(L,b)^2.
            if energy*b*b - square != common**2:
                continue
            root = (scale//common)*b
            if root < 6*b:
                continue
            full = path + (b,)
            ds = (1,) + tuple(sorted(root//a for a in full))
            assert root**2 == sum(d*d for d in ds) and lcm(*full) == root
            primes, q, _ = decomposition(root**2)
            reason, _ = obstruction(ds, root**2, primes, q, root)
            reasons[reason] += 1
            original_occurrences += ds == degrees

    visit(prefix, scale, energy, 4)
    assert original_occurrences == 1
    print('Unpruned rank-39 four-slot parent:', dict(reasons), 'total:', sum(reasons.values()))


def audit(path, check_tails=False, vacuum_trace=False, subtree=False):
    with ZipFile(path) as outer:
        source_zip = outer.read('rank45/census/source.zip')
    with ZipFile(BytesIO(source_zip)) as source:
        raw_zip = source.read('supplement/census/reference-census.zip')
    by_rank = Counter()
    reasons = Counter()
    detail = Counter()
    seen = set()
    tail_states = {}
    prefixes = {}
    vacuum_failures = Counter()
    with ZipFile(BytesIO(raw_zip)) as archive:
        for rank in range(1,45):
            raw = archive.read(f'ranks/{rank:02}/raw-census.jsonl.gz')
            for line in gzip.decompress(raw).splitlines():
                listed_rank, _, _, _, original = json.loads(line)
                degrees = tuple(sorted(original))
                assert listed_rank == rank == len(degrees)
                assert degrees.count(1) == 1 and min(degrees[1:]) >= 6
                dimension = sum(x*x for x in degrees)
                primes, q, root = decomposition(dimension)
                assert q*root**2 == dimension and all(root % x == 0 for x in degrees)
                denominators = [root//x for x in degrees[1:]]
                assert lcm(*denominators) == root
                reason, witness = obstruction(degrees, dimension, primes, q, root)
                reasons[reason] += 1
                detail[reason, witness] += 1
                by_rank[rank, q==1] += 1
                seen.add(degrees)
                if vacuum_trace and reason not in ('mass', 'principal gcd'):
                    if test_vacuum_trace(Counter(degrees[1:]), dimension, primes):
                        vacuum_failures[reason] += 1
                if check_tails:
                    bs = sorted(denominators)
                    prefix_lcm = lcm(*bs[:-2])
                    energy = q*prefix_lcm**2 - sum((prefix_lcm//b)**2 for b in bs[:-2])
                    state = (prefix_lcm, energy, bs[-3], primes)
                    prefixes[q, tuple(bs[:-2])] = state
                    tail_states.setdefault(state, set()).add(
                        (bs[-2], root//prefix_lcm, degrees[1], degrees[2]))
    assert sum(reasons.values()) == len(seen) == 18199, "Frozen census size or uniqueness changed"
    if check_tails:
        admissible = recorded = narrow = 0
        by_state = {}
        for state, expected in tail_states.items():
            alternatives = enumerate_tails(state)
            by_state[state] = alternatives
            assert expected <= alternatives
            admissible += len(alternatives)
            recorded += len(expected)
            L, E, last, _ = state
            narrow += isqrt(73*L*L//(36*E)) - max(last, isqrt(L*L//E)+1) <= 64
        print('Distinct terminal states:',len(tail_states),'narrow intervals:',narrow)
        print('Admissible tails:',admissible,'represented state/tail pairs:',recorded)
        completions = set()
        for (_, prefix), state in prefixes.items():
            for _, scale, d, e in by_state[state]:
                root = state[0]*scale
                degree_list = [root//b for b in prefix] + [d, e]
                completions.add((1,) + tuple(sorted(degree_list)))
        assert seen <= completions
        extra = Counter()
        for degrees in completions - seen:
            dimension = sum(x*x for x in degrees)
            primes, q, root = decomposition(dimension)
            if any(sum(x % p == 0 for p in primes) < 2 for x in degrees[1:]):
                extra['prime-power degree'] += 1
            else:
                reason, _ = obstruction(degrees, dimension, primes, q, root)
                extra[reason] += 1
        print('Distinct full prefixes:', len(prefixes), 'reconstructed multisets:', len(completions))
        print('Additional multisets by obstruction:', dict(extra))
    if subtree:
        rank39 = [degrees for degrees in seen if len(degrees) == 39]
        assert len(rank39) == 1
        check_rank39_parent(rank39[0])
    if vacuum_trace:
        print('Additional exclusions by the vacuum trace after mass and gcd:', dict(vacuum_failures))
    print('rank square nonsquare')
    for rank in range(1,45):
        if by_rank[rank,True] + by_rank[rank,False]:
            print(rank, by_rank[rank,True], by_rank[rank,False])
    print('Totals:', dict(reasons), 'distinct multisets:', len(seen))
    for (reason, witness), number in sorted(detail.items(),key=lambda item: str(item[0])):
        if reason in ('four-column trace', 'effective gcd'):
            print(reason, witness, number)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O so all verification assertions are active.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('zipfile')
    parser.add_argument('--tails', action='store_true', help='enumerate all pairs at archived two-slot states')
    parser.add_argument('--vacuum-trace', action='store_true', help='test the additional block-mass condition')
    parser.add_argument("--subtree", action="store_true", help="check the entire unpruned four-slot parent at rank 39")
    args = parser.parse_args()
    audit(args.zipfile, args.tails, args.vacuum_trace, args.subtree)
