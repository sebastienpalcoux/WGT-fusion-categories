"""Check the raw degree multisets in the 27 November rank-45 distribution.

Usage: python3 rank45_referee_check.py rank45_revised.zip
Requires SymPy. The default checks use no producer code or witness assignment.
Add --compare-terminal to test the two hash-pinned release routines against a divisor-pair oracle.
"""
from collections import Counter
from functools import lru_cache
from gzip import decompress
from io import BytesIO
from itertools import combinations, combinations_with_replacement, product
from math import ceil, gcd, isqrt
from fractions import Fraction
from pathlib import Path
import json
import sys
from zipfile import ZipFile

from sympy import Matrix, divisors, factorint


@lru_cache(maxsize=None)
def prime_powers(number):
    return tuple((int(p), int(e)) for p, e in factorint(number).items())


def necessary_principal(multiplicity, codegree, prime):
    possible = []
    for y in multiplicity:
        if codegree[y] % prime:
            continue
        for x, count in multiplicity.items():
            if x % prime == 0:
                continue
            g = gcd(x, y)
            if g == 1 or prime >= 2 * count * g or count * (x // g)**2 >= codegree[y]:
                break
        else:
            possible.append(y)
    return possible


def classify(degrees, dimension, q, root, primes):
    multiplicity = Counter(degrees[1:])
    codegree = {x: dimension // x**2 for x in multiplicity}
    for p in primes:
        eligible_mass = sum(multiplicity[x] * x**2 for x in multiplicity if codegree[x] % p == 0)
        if 2 * p * min(multiplicity) * eligible_mass < (p - 1) * dimension:
            return 'mass', p
    for p in primes:
        eligible = necessary_principal(multiplicity, codegree, p)
        if gcd(*eligible) != 1:
            return 'principal', p
    for p in primes:
        if q not in (2, 3, 5) or p == q or root % p:
            continue
        x = root // p
        unpaired = 2*x not in multiplicity and (x % 2 or x//2 not in multiplicity)
        if x in multiplicity and (q == 2 or unpaired) and gcd(*(y for y in multiplicity if y % p)) != 1:
            return 'effective', (q, p)
    for x, count in multiplicity.items():
        if q % 3 == 0 and (root // x) % 3 and count % 3:
            if 2*x not in multiplicity and (x % 2 or x//2 not in multiplicity):
                return 'ternary', x
    n = root // 5
    proper = sorted(x for x in multiplicity if x % 5 and x != n)
    if q != 1 or root % 5 or n % 5 == 0 or root % 81 or multiplicity[n] != 5:
        raise ValueError(('unexcluded', degrees))
    if len(proper) != 4 or any(multiplicity[x] != 1 or x % 5 not in (1,4) for x in proper):
        raise ValueError(('unsupported trace pattern', proper))
    principal = set(necessary_principal(multiplicity, codegree, 3))
    signed = [x if x % 5 == 1 else -x for x in proper if x in principal]
    modulus = 3**dict(prime_powers(dimension // n))[3]
    residues = {(1 + sum(a*b for a,b in zip(bits,signed))) % modulus
                for bits in product((0,1), repeat=len(signed))}
    if 0 in residues:
        raise ValueError(('admissible trace', degrees))
    return 'trace', tuple(proper)


def main(path):
    with ZipFile(path) as outer:
        source = outer.read('rank45/census/source.zip')
    with ZipFile(BytesIO(source)) as packed:
        raw = packed.read('supplement/census/reference-census.zip')
    counts, by_rank, trace_shapes = Counter(), Counter(), Counter()
    high_four_counts = Counter()
    seen, first = set(), {}
    with ZipFile(BytesIO(raw)) as archive:
        for rank in range(1, 45):
            rows = decompress(archive.read(f'ranks/{rank:02d}/raw-census.jsonl.gz')).splitlines()
            for row in rows:
                degrees = tuple(sorted(json.loads(row)[-1]))
                if len(degrees) != rank or degrees.count(1) != 1 or degrees in seen:
                    raise ValueError(('invalid multiset', degrees))
                seen.add(degrees)
                dimension = sum(x*x for x in degrees)
                factors = prime_powers(dimension)
                q = 1
                for p, exponent in factors:
                    if exponent % 2:
                        q *= p
                root = isqrt(dimension // q)
                assert q*root**2 == dimension and all(root % x == 0 for x in degrees)
                name, witness = classify(degrees, dimension, q, root, [p for p,_ in factors])
                counts[name] += 1
                if rank == 44 and q == 1 and root % 4 == 0:
                    n_fours = degrees.count(root // 4)
                    high_four_counts[n_fours] += 1
                    if root == 136080 and n_fours == 9:
                        high_four_counts["example"] += 1
                by_rank[rank,q == 1] += 1
                first.setdefault(name,(rank,dimension,witness,sorted(Counter(degrees).items())))
                if name == 'trace':
                    trace_shapes[witness] += 1
    assert counts == {'mass': 9992, 'principal': 7564, 'effective': 379, 'ternary': 20, 'trace': 244}
    assert len(seen) == 18199
    assert (high_four_counts[9], high_four_counts[10], high_four_counts["example"]) == (1361, 635, 686)
    print("Rank-44 square rows with nine and ten fours", high_four_counts[9], high_four_counts[10])
    print("Rank-44 square rows at 136080 with nine fours", high_four_counts["example"])
    print('Distinct multisets', len(seen))
    print('Independent first obstruction', sorted(counts.items()))
    print('Trace shapes', sorted(trace_shapes.items()))
    for rank in range(1,45):
        if by_rank[rank,True]+by_rank[rank,False]:
            print('rank, square, nonsquare', rank, by_rank[rank,True], by_rank[rank,False])
    for key,sample in first.items():
        print('Example',key,sample)


def proper_prime_witnesses(root, prime):
    """Signed Weyl coefficients and proper degrees in a five- or seven-packet."""
    packet_degree = root // prime
    sign = -1 if packet_degree % prime == 1 else 1
    choices = []
    for degree in map(int, divisors(packet_degree)):
        if degree == packet_degree or sum(degree % p == 0 for p in (2, 3, 5, 7)) < 2:
            continue
        for coefficient in (-2, -1, 1, 2):
            if (packet_degree // degree) * coefficient % prime == 1:
                choices.append((degree, coefficient))

    witnesses = set()
    for size in ((4,) if prime == 5 else (3, 6)):
        allowed = [entry for entry in choices if size == 3 or abs(entry[1]) == 1]
        for group in combinations_with_replacement(allowed, size):
            if sum(a*a for d, a in group) != prime - 1 or sum(d*a for d, a in group) != sign:
                continue
            degrees = tuple(sorted(d for d, a in group))
            if gcd(*degrees) == 1 and len(set(degrees)) >= 3 and all(
                gcd(d, e) > 1 for d, e in combinations(degrees, 2)
            ):
                witnesses.add(degrees)
    return witnesses


def dyadic_deficit_profiles(root, slots):
    """Enumerate dyadic partitions by their largest allowed term."""
    top_exponent = 2 * ((root & -root).bit_length() - 1)
    scale = 2**top_exponent

    @lru_cache(maxsize=None)
    def expansions(remaining, energy, exponent):
        if energy == 0:
            return ((),)
        if remaining == 0 or exponent > top_exponent:
            return ()
        term = scale >> exponent
        if energy > remaining * term:
            return ()
        out = []
        for copies in range(min(remaining, energy // term) + 1):
            denominator = 2**((exponent + 1) // 2)
            parts = (denominator,) * copies
            for tail in expansions(remaining-copies, energy-copies*term, exponent+1):
                out.append(parts + tail)
        return tuple(out)

    powers = []
    power = 9
    while root % power == 0:
        powers.append(power)
        power *= 3
    profiles = set()
    for count in range(1, slots//2 + 1):
        for packet in combinations_with_replacement(powers, count):
            deficit = sum(Fraction(3, b*b) for b in packet)
            for sign, trace in product((-1, 1), (-1, 0, 1)):
                rest = scale * (1 - Fraction(9-trace, 16) - Fraction(1, 5) -
                                Fraction(1, 7) - deficit - Fraction(sign, root))
                if rest.denominator == 1 and rest >= 0:
                    for parts in expansions(slots - 2*count, int(rest), 5):
                        profiles.add((count, deficit, parts))
    return profiles


def high_four_endpoint(root):
    five, seven = (proper_prime_witnesses(root, prime) for prime in (5, 7))
    unions = set()
    for left, right in product(five, seven):
        if tuple(x for x in left if x % 7) == tuple(x for x in right if x % 5):
            unions.add(tuple(sorted((Counter(left) | Counter(right)).elements())))
    fixed = [1] + [root//4]*9 + [root//5]*5 + [root//7]*7
    slots = 44 - len(fixed) - min(map(len, unions))
    profiles = dyadic_deficit_profiles(root, slots)
    targets = set()
    for proper, (count, deficit, dyadic) in product(unions, profiles):
        known = fixed + list(proper) + [root//b for b in dyadic]
        room = 44 - len(known)
        if room < 2*count:
            continue
        needed = (2*deficit/3 - Fraction(room, 729)) / (Fraction(1, 81)-Fraction(1, 729))
        nines = max(0, ceil(needed))
        energy = root**2 - sum(d*d for d in known) - nines*(root//9)**2
        if room >= nines and energy >= 0 and energy % 1225 == 0:
            targets.add((room-nines, energy//1225))

    squares = [int(d//35)**2 for d in divisors(root)
               if d % 35 == 0 and root//d > 4 and root//d not in (5, 7)]
    max_slots = max((h for h, energy in targets), default=0)
    sums = {0: {0}}
    for slots in range(1, (max_slots+1)//2 + 1):
        previous = sums[slots-1]
        sums[slots] = previous | {partial+square for partial in previous for square in squares}
    successes = sum(any(energy-v in sums[h-h//2] for v in sums[h//2])
                    for h, energy in targets)
    return len(unions), len(profiles), len(targets), max_slots, successes


def mass_budget(k, small_prime, large_prime, small_present, large_present):
    positions = [2, 2, 12, 4*small_prime, 4*large_prime, 12*small_prime*large_prime]
    positions.extend([3] * (2*k) + [6] * (4-2*k))
    for prime, present in ((small_prime, small_present), (large_prime, large_present)):
        positions.extend([prime if present else 2*prime] * (2*(prime-1)))
    if len(positions) > 44:
        return Fraction(0)
    positions.extend([4] * (44-len(positions)))
    return sum(Fraction(1, b*b) for b in positions)


def check_mass_budgets():
    options = tuple(product((False, True), repeat=2))
    results = (max(mass_budget(2, 5, 11, *pair) for pair in options),
               max(mass_budget(0, 5, 7, *pair) for pair in options if sum(pair) <= 1),
               max(mass_budget(k, 5, 7, False, False) for k in (1, 2)))
    expected = (Fraction(11977, 6600), Fraction(3681, 1960), Fraction(57959, 29400))
    if results != expected:
        raise ValueError(results)
    print("Lemma 7.9 mass budgets", *results)


def check_gram():
    signs = tuple(product((-1, 1), repeat=2))
    packets = ((80, (1, -1, -2, 0)), (112, (1, 0, 0, -1)))
    square = range(4)
    minors = [idx for size in range(1, 5) for idx in combinations(square, size)]
    survivors = set()
    tested = 0
    for first_y, (first_a, first_u) in product((-2, 0, 2), signs):
        for tail in combinations_with_replacement(signs, 7):
            rows = [(1, first_a, first_y, first_u)] + [(1, a, 0, u) for a, u in tail]
            terms = list(packets) + [(35, row) for row in rows]
            matrix = [[560*(i==j) - sum(w*v[i]*v[j] for w, v in terms)
                       for j in square] for i in square]
            tested += 1
            if any(matrix[i][i] < 0 for i in square):
                continue
            if any(matrix[i][i]*matrix[j][j] < matrix[i][j]**2
                   for i, j in combinations(square, 2)):
                continue
            if any(Matrix([[matrix[i][j] for j in ids] for i in ids]).det() < 0 for ids in minors):
                continue
            alpha = sum(r[1] for r in rows)
            beta = sum(r[3] for r in rows)
            kappa = sum(r[1]*r[3] for r in rows)
            survivors.add((first_y, first_a, first_u, alpha, beta, kappa))
            if Matrix(matrix)*Matrix((6, -1, -7, 1)) != Matrix.zeros(4, 1):
                raise ValueError(matrix)
    if tested != 1440 or survivors != {(2, -1, -1, 4, 2, 2)}:
        raise ValueError((tested, survivors))
    print("Lemma 7.13 configurations and surviving parameters", tested, sorted(survivors))


def terminal_oracle(common, energy, primes):
    available = [int(d) for d in divisors(common) if sum(d % p == 0 for p in primes) >= 2]
    solutions = []
    for d, e in combinations_with_replacement(available, 2):
        quotient, remainder = divmod(1+d*d+e*e, energy)
        k = isqrt(quotient)
        if remainder or k*k != quotient or gcd(k, 10*d*e) != 1:
            continue
        if all(p in primes for p, exponent in prime_powers(k)):
            solutions.append((k*common//e, k, d, e))
    return solutions


def compare_frozen_terminal(outer_path):
    """Run only the two hash-pinned files from this particular distribution."""
    import hashlib
    from tempfile import TemporaryDirectory

    sources = {
        "engine/denominators.py": "113efe938b13424a391cd4a43c2574912cd7786945e12547def693560a549571",
        "engine_src/terminal_fast.py": "6eed1861a695018296a646edcdfb7ab03f1a773d688c9ab1b6518fd29d6d8a1b",
    }
    with ZipFile(outer_path) as outer:
        packed = outer.read("rank45/census/source.zip")
    with ZipFile(BytesIO(packed)) as inner:
        reference = inner.read("supplement/census/reference-census.zip")
    with TemporaryDirectory() as folder, ZipFile(BytesIO(reference)) as archive:
        for name, digest in sources.items():
            code = archive.read("source/" + name)
            if hashlib.sha256(code).hexdigest() != digest:
                raise ValueError("Unexpected frozen source: " + name)
            (Path(folder) / Path(name).name).write_bytes(code)
        sys.path.insert(0, folder)
        try:
            import terminal_fast as fast
        finally:
            sys.path.remove(folder)
        original = fast.reference_terminal
        calls = 0

        def observed(*args, **kwargs):
            nonlocal calls
            calls += 1
            return original(*args, **kwargs)

        fast.reference_terminal = observed
        primes = (2, 3, 5, 7)
        lcms = (6, 12, 18, 30, 42, 60, 90, 120, 210, 315, 420, 840, 1260, 2520, 44100)
        cases = total = 0
        for common in lcms:
            for energy in range(1, 161):
                solutions = terminal_oracle(common, energy, primes)
                for lo, hi in ((1, 65), (1, 130), (7, 250), (65, 130)):
                    for fixed in (False, True):
                        expected = {s for s in solutions if lo <= s[0] <= hi and
                                    (not fixed or all(common*s[1] % p == 0 for p in primes))}
                        actual = set(fast.terminal(common, energy, lo, hi, primes, fixed_support=fixed))
                        if actual != expected:
                            raise ValueError((common, energy, lo, hi, fixed, actual ^ expected))
                        cases += 1
                        total += len(actual)
        main_calls = calls
        fast.MAX_SCALE_CANDIDATES = 0
        for common in (30, 210, 420, 44100):
            for energy in range(1, 81):
                expected = {s for s in terminal_oracle(common, energy, primes) if 1 <= s[0] <= 250}
                actual = set(fast.terminal(common, energy, 1, 250, primes, fixed_support=False))
                if actual != expected:
                    raise ValueError((common, energy, actual ^ expected))
        result = (cases, total, main_calls, calls - main_calls)
        if result != (19200, 189, 3000, 200):
            raise ValueError(result)
        print("Terminal grid, solutions, reference calls, cap-zero fallback entries", *result)


if __name__ == '__main__':
    if len(sys.argv) not in (2, 3) or (len(sys.argv) == 3 and sys.argv[2] != "--compare-terminal"):
        raise SystemExit("Usage: python3 rank45_referee_check.py rank45_revised.zip")
    main(Path(sys.argv[1]))
    check_mass_budgets()
    check_gram()
    for root, expected in ((136080, (13, 0, 0, 0, 0)), (15482880, (39, 218, 5092, 5, 0))):
        actual = high_four_endpoint(root)
        if actual != expected:
            raise ValueError((root, actual, expected))
        print("High-four root, unions, deficit profiles, targets, maximal slots, survivors", root, *actual)
    if len(sys.argv) == 3:
        compare_frozen_terminal(Path(sys.argv[1]))
