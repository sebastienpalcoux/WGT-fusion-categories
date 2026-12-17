"""Negative transfer, rank and partner tests. Run python3 check.py with g++ available."""
from contextlib import redirect_stdout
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
        solve('match',combined,output)
        print(output.read_text(),end='')


if __name__ == '__main__':
    main()
