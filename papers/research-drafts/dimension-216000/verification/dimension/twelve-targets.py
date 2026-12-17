
"""Verification for a nonconstant list of residues in a homogeneous 80-block.
Run next to twelve-targets.cpp, twelve-hom.py and the transfer directory.
"""
from pathlib import Path
import argparse
import os
import runpy
import subprocess
import sys
import tempfile


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--ubsan', action='store_true')
    args = p.parse_args()
    here = Path(__file__).resolve().parent
    source = here / 'transfer'
    flags = ['-std=c++17', '-O3', '-Wall', '-Wextra']
    if args.ubsan:
        flags += ['-fsanitize=undefined', '-fno-sanitize-recover=all']
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)

        def run(cmd, inp=None, out=None):
            with (d/inp if inp else Path(os.devnull)).open('rb') as f:
                if out:
                    with (d/out).open('wb') as g:
                        subprocess.run(cmd, cwd=d, stdin=f, stdout=g, check=True)
                else:
                    subprocess.run(cmd, cwd=d, stdin=f, check=True)

        for n in ('matrices', 'mixed', 'manydegrees', 'manymatrix', 'twelve-targets'):
            path = (here if n == 'twelve-targets' else source) / (n + '.cpp')
            run([os.environ.get('CXX', 'g++'), *flags, str(path), '-o', n])
        # The original mixed-height assignments, before the small-height tests.
        run([sys.executable, '-B', str(source/'generate.py'), 'mixed'])
        run(['./matrices', 'mixed'], 'systems.in', 'systems.mat')
        run([sys.executable, '-B', str(source/'wild.py'), 'mixed'])
        run(['./mixed', 'both'], 'augmented.mat', 'few')
        run(['./manydegrees', 'both'], None, 'many.in')
        run(['./manymatrix', 'both'], 'many.in', 'many')
        # The full-rank homogeneous list, before imposing any witness tests.
        profiles = runpy.run_path(str(here/'twelve-hom.py'))['profiles']
        with (d/'hom').open('w') as g:
            for m, M, a, plus, minus, f in profiles():
                n = len(a)
                values = [n, *m, *a]
                for row in M:
                    values.extend(row)
                values.append(len(plus)+len(minus))
                for (row, size), degree in zip(plus+minus, f[n:]):
                    values.extend([degree, *row])
                print(*values, file=g)
        run(['./twelve-targets'])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    main()

