"""Fourth shape through S_p of minimum dyadic valuation one.
Run python3 check_four.py with g++ available.  The matrix generator
is identical to verify72/negative/matrix.py in the first shape test.
"""
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import exception
import matrix
import odd

EXPECTED = """matrices signed_sets vectors spectra
1337 128602 31757994 4668
p m_p max_m_q lambda3 cost count
7 1 5 1 28 160
7 1 5 1 30 96
7 5 1 1 7 16
7 5 1 1 28 16
"""

def through_six():
    for m in matrix.weights(6):
        if all(x == 1 for x in m) and sum(m) % 4:
            continue
        for x in matrix.allmat(m):
            matrix.validate(x)
            w = x[0] + x[1]
            yield (len(m), len(w)) + w + sum(matrix.matrix(x), ())

def main():
    exception.check()
    odd.check()
    path = Path(__file__).resolve().parent
    with TemporaryDirectory() as base:
        exe = Path(base) / 'four'
        run(['g++', '-O3', '-std=c++17', str(path/'four.cpp'), '-o', str(exe)], check=True)
        data = ''.join(' '.join(map(str, row)) + '\n' for row in through_six())
        result = run([str(exe)], input=data, capture_output=True, text=True, check=True)
        print(result.stdout,end='')
        assert result.stdout == EXPECTED

if __name__ == '__main__':
    main()
