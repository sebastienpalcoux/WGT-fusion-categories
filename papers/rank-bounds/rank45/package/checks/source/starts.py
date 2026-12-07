"""Bounded comparison of nonsquare start pairs/supports and seed integer bounds.

Usage: python3 -B checks/source/starts.py (from the extracted package)
This does not execute the producer or establish its census coverage.
"""
import importlib.util
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import json
from itertools import combinations
from math import isqrt, lcm
from pathlib import Path
import sys

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parents[2]
temporary = TemporaryDirectory(prefix='rank45-starts-')
with ZipFile(root / 'census/source.zip') as outer:
    reference = outer.read('supplement/census/reference-census.zip')
reference_hash = sha256(reference).hexdigest()
assert reference_hash == '930547c7156974c7b6af6c52025c61bd93de01014f10c766d166a16bd4753ffc'
with ZipFile(BytesIO(reference)) as archive:
    for name in archive.namelist():
        if name.startswith('source/') and not name.endswith('/'):
            destination = Path(temporary.name) / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(archive.read(name))
source = Path(temporary.name) / 'source'
sys.path[:0] = [str(source / 'engine'), str(source)]
spec = importlib.util.spec_from_file_location('frozen_nonsquare', source / 'engine_src/nonsquare.py')
native = importlib.util.module_from_spec(spec)
spec.loader.exec_module(native)


def primes_to(n):
    return [p for p in range(2, n + 1) if all(p % d for d in range(2, isqrt(p) + 1))]


def factor(n):
    result = []
    for p in range(2, isqrt(n) + 2):
        if n % p:
            continue
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        result.append((p, e))
    if n > 1:
        result.append((n, 1))
    return result


def independent_pairs(rank):
    result = []
    for f in range(8, rank - 1):
        q = 1
        b = 1
        for p, e in factor(f):
            b *= p ** (e // 2)
            if e % 2:
                q *= p
        if b >= 2 and q >= 2 and f != 8:
            result.append((b, q))
    return sorted(result)


def independent_fiber(q):
    odd = [p for p, _ in factor(q) if p != 2]
    product = 1
    for p in odd:
        product *= (p + 1) // 2
    candidates = [(2 if q % 2 == 0 else 1) * product]
    candidates += [product // ((p + 1) // 2) * ((p + 3) // 2) for p in odd]
    return max(candidates)


def independent_supports(rank, b, q):
    required = {p for p, _ in factor(2 * b * q)}
    fiber = independent_fiber(q)
    inactive = max(4, fiber) if q == 3 else fiber
    minimum = 4 if q * b * b == 18 else 3
    # No optional prime with p-1 above the complete budget can occur.
    optional = [p for p in primes_to(rank) if p not in required and fiber * (p - 1) <= rank - inactive]
    result = set()
    for size in range(len(optional) + 1):
        for group in combinations(optional, size):
            support = required | set(group)
            if len(support) < minimum:
                continue
            activity = [p for p in support if p > 2 and q % p]
            if inactive + fiber * sum(p - 1 for p in activity) <= rank:
                result.add(tuple(sorted(support)))
    return result


maxima = {key: 0 for key in ('common', 'scaled_target', 'scaled_upper', 'support_size', 'activity_size', 'fiber')}
starts = supports = 0
for rank in range(1, 45):
    pairs = independent_pairs(rank)
    assert pairs == list(native.start_pairs(rank)), ('start pairs', rank)
    for b, q in pairs:
        starts += 1
        expected = independent_supports(rank, b, q)
        assert expected == set(native.supports(b, q, rank)), ('supports', rank, b, q)
        assert independent_fiber(q) == native.fiber_floor(q), ('fiber', q)
        for ps in expected:
            supports += 1
            activity = [p for p in ps if p > 2 and q % p]
            thresholds = {b + 1, *((b // p + 1) * p for p in activity)}
            common = lcm(6, *thresholds)
            scale = common * common
            values = dict(common=common, scaled_target=q * b * b * scale,
                          scaled_upper=(rank - 1) * scale + scale // 36,
                          support_size=len(ps), activity_size=len(activity), fiber=independent_fiber(q))
            for key, value in values.items():
                maxima[key] = max(maxima[key], value)
assert maxima['common'] < 2 ** 64
assert maxima['scaled_target'] < 2 ** 128 and maxima['scaled_upper'] < 2 ** 128
assert maxima['support_size'] <= 5 and maxima['activity_size'] <= 4
print(json.dumps(dict(status='passed', created_utc=datetime.now(timezone.utc).isoformat(),
                     script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                     reference_census_sha256=reference_hash,
                     ranks=44, start_pair_cases=starts,
                     rank_start_support_cases=supports, maxima=maxima,
                     scope='Independent finite start/support comparison and seed word bounds; no producer execution or global coverage claim.'), indent=2))

temporary.cleanup()
