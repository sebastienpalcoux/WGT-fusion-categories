"""Bounded differential checks of the frozen square terminal optimization.

Usage: python3 -B checks/source/terminal.py (from the extracted package).
This check neither modifies producer files nor replays the complete census.
"""

from datetime import datetime, timezone
from io import BytesIO
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import hashlib
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True

root = Path(__file__).resolve().parents[2]
temporary = TemporaryDirectory(prefix='rank45-terminal-')
with ZipFile(root / 'census/source.zip') as outer:
    reference = outer.read('supplement/census/reference-census.zip')
reference_hash = hashlib.sha256(reference).hexdigest()
assert reference_hash == '930547c7156974c7b6af6c52025c61bd93de01014f10c766d166a16bd4753ffc'
with ZipFile(BytesIO(reference)) as archive:
    for name in archive.namelist():
        if name.startswith('source/') and not name.endswith('/'):
            destination = Path(temporary.name) / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(archive.read(name))
source = Path(temporary.name) / 'source'
sys.path[:0] = [str(source / "engine"), str(source / "engine_src")]

import terminal_fast
from denominators import terminal as reference_terminal

fallback_calls = 0


def observed_reference(*args, **kwargs):
    global fallback_calls
    fallback_calls += 1
    return reference_terminal(*args, **kwargs)


terminal_fast.reference_terminal = observed_reference

primes = (2, 3, 5, 7)
lcms = (6, 12, 18, 30, 42, 60, 90, 120, 210, 315, 420, 840, 1260, 2520, 44100)
intervals = ((1, 65), (1, 130), (7, 250), (65, 130))
checks = rows = 0
for common in lcms:
    for energy in range(1, 161):
        for low, high in intervals:
            for fixed in (False, True):
                expected = set(reference_terminal(common, energy, low, high, primes,
                                                  fixed_support=fixed))
                actual = set(terminal_fast.terminal(common, energy, low, high, primes,
                                                     fixed_support=fixed))
                if actual != expected:
                    raise RuntimeError((common, energy, low, high, fixed,
                                        expected - actual, actual - expected))
                checks += 1
                rows += len(expected)

ordinary_fallback_calls = fallback_calls
# Change the module object in memory only, to exercise the fallback branch.
terminal_fast.MAX_SCALE_CANDIDATES = 0
cap_zero_checks = cap_zero_early_exits = 0
for common in (30, 210, 420, 44100):
    for energy in range(1, 81):
        expected = set(reference_terminal(common, energy, 1, 250, primes,
                                          fixed_support=False))
        before_calls = fallback_calls
        actual = set(terminal_fast.terminal(common, energy, 1, 250, primes,
                                             fixed_support=False))
        if actual != expected:
            raise RuntimeError((common, energy, expected - actual, actual - expected))
        cap_zero_checks += 1
        if fallback_calls == before_calls:
            if energy % 8 not in (0, 4, 7) or expected:
                raise RuntimeError(('Unexpected cap-zero early exit', common, energy))
            cap_zero_early_exits += 1

cap_zero_fallback_calls = fallback_calls - ordinary_fallback_calls
if (checks, rows, ordinary_fallback_calls, cap_zero_checks,
        cap_zero_fallback_calls, cap_zero_early_exits) != (19200, 189, 3000, 320, 200, 120):
    raise RuntimeError('Unexpected terminal or fallback coverage')

files = ("engine_src/terminal_fast.py", "engine/denominators.py")
print(json.dumps({
    "status": "passed",
    "created_utc": datetime.now(timezone.utc).isoformat(),
    "reference_census_sha256": reference_hash,
    "scope": "Bounded terminal differential checks with observed fallback entries; no census replay.",
    "source_sha256": {name: hashlib.sha256((source / name).read_bytes()).hexdigest()
                      for name in files},
    "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "terminal_comparisons": checks,
    "summed_solution_set_sizes": rows,
    "terminal_fallback_entries": ordinary_fallback_calls,
    "cap_zero_comparisons": cap_zero_checks,
    "cap_zero_fallback_entries": cap_zero_fallback_calls,
    "cap_zero_early_exits": cap_zero_early_exits,
    "cap_zero_early_exit_reason": "Energy has forbidden residue 0, 4 or 7 modulo 8.",
    "lcms": lcms,
    "energy_range": [1, 160],
    "intervals": intervals,
    "fixed_support": [False, True],
    "primes": primes,
    "fallback_lcms": [30, 210, 420, 44100],
    "fallback_energy_range": [1, 80],
    "fallback_interval": [1, 250]
}, indent=2))

temporary.cleanup()
