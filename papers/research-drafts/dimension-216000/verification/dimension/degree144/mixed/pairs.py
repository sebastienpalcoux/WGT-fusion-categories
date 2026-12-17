"""Eliminate paired blocks. Run python3 pairs.py with g++ available."""
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from functools import lru_cache
from pathlib import Path
from shutil import copyfileobj
from subprocess import run
from tempfile import TemporaryDirectory

import matrix
import saturated


def append_matrix(X, label, target):
    matrix.validate(X)
    weights = X[0] + X[1]
    print(label, len(weights), *weights, *sum(matrix.matrix(X), ()), file=target)


def through_six(target):
    label = 0
    for m in matrix.weights(6):
        if all(w == 1 for w in m) and sum(m) % 4:
            continue
        for X in matrix.allmat(m):
            append_matrix(X, label, target)
            matrix.output(X, label)
            label += 1
    return label


def eight(target):
    label = 2000
    for i, modes, F, J, D in saturated.matrices():
        r = len(F)
        R = tuple(tuple(2 * modes[j] * (j == k) for k in range(r))
                  for j in range(r))
        A = tuple(tuple(x + 2 * (j == k) for j, x in enumerate(row))
                  for k, row in enumerate(J))
        X = ((1,) * 8, (1,) * r, R, F, (), (), A, ())
        append_matrix(X, label, target)
        B = matrix.matrix(X)
        assert all(x == 4 * B[j][k] + 32 * (j == k)
                   for j, row in enumerate(matrix.mul(B, B)) for k, x in enumerate(row))
        print(label, r, i, *modes, *sum(F, ()), *sum(J, ()), *sum(D, ()))
        label += 1
    return label - 2000


@lru_cache(None)
def injection(out, inside):
    if not out:
        return True
    x = out[-1]
    return any(t % x == 0 and (t // x) % 2 and
               injection(out[:-1], inside[:i] + inside[i+1:])
               for i, t in enumerate(inside))


def parse(line):
    p = iter(map(int, line.split()))
    E, q, L, c = (next(p) for _ in range(4))

    def group():
        degrees = tuple(next(p) for _ in range(next(p)))
        return degrees, next(p) if len(degrees) == 1 else None

    out, u = group()
    inside, v = group()
    assert next(p, None) is None
    return (E, L), q, (c, out, inside, u, v)


def match(name):
    groups = defaultdict(lambda: (Counter(), Counter()))
    total = 0
    for line in open(name):
        key, q, item = parse(line)
        groups[key][q == 7][item] += 1
        total += 1
    print('individual records', total, flush=True)
    surviving = 0
    for key, (left, right) in sorted(groups.items()):
        if not left or not right:
            continue
        pairs = singles = residue = 0
        for (c, out, inside, u, v), k in left.items():
            for (d, out2, inside2, u2, v2), l in right.items():
                if c+d > 35 or not injection(out, inside2) or not injection(out2, inside):
                    continue
                pairs += k*l
                if None in (u, v, u2, v2):
                    continue
                singles += k*l
                if u == v2 and v == u2:
                    residue += k*l
        print('common', *key, pairs, singles, residue, flush=True)
        surviving += pairs - singles + residue
    print('remaining', surviving, flush=True)
    assert surviving == 0


def main():
    path = Path(__file__).resolve().parent
    with TemporaryDirectory() as base:
        root = Path(base)
        data, records, combined, output, log = [root / name for name in
                                               ('data', 'records', 'combined', 'output', 'log')]

        def solve(name, src, result, mode='w'):
            exe = root / name
            run(['g++', '-std=c++17', '-O3', str(path / (name + '.cpp')),
                 '-o', str(exe)], check=True)
            with open(src) as f, open(result, mode) as g, open(log, 'w') as h:
                run([str(exe)], stdin=f, stdout=g, stderr=h, check=True)

        with open(combined, 'w') as target:
            for engine, gen, mode in (('single', through_six, 'w'), ('complete', eight, 'a')):
                with open(data, 'w') as f, redirect_stdout(f):
                    count = gen(target)
                solve(engine, data, records, mode)
                rows = [tuple(map(int, line.split())) for line in open(log)]
                assert len(rows) == count
                print('degree lists', engine, count, sum(row[-1] for row in rows), flush=True)
            print(-1, file=target)
            with open(records) as f:
                copyfileobj(f, target)
        solve('join', combined, output)
        print('tests', open(log).readlines()[-1].strip(), flush=True)
        match(output)


if __name__ == '__main__':
    main()
