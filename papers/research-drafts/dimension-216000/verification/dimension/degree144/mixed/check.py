
"""The two simultaneous omission tests. Run python3 check.py with g++ available."""
from matrix import *
from contextlib import redirect_stdout
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

def solve(name, records, process):
    path = Path(__file__).resolve().parent
    with TemporaryDirectory() as base:
        exe = Path(base)/name
        run(['g++','-O3','-std=c++17',str(path/(name+'.cpp')),'-o',str(exe)],check=True)
        data, outcome, counts = [Path(base)/k for k in ('data','out','cost')]
        with open(data,'w') as f, redirect_stdout(f):
            records()
        with open(data) as src, open(outcome,'w') as target, open(counts,'w') as log:
            run([str(exe)],stdin=src,stdout=target,stderr=log,check=True)
        process(outcome,counts)

def throughsix():
    j = 0
    for m in weights(6):
        if all(w == 1 for w in m) and sum(m)%4:
            continue  # trace of B squared
        for X in allmat(m,minr=2):
            validate(X)
            output(X,j)
            j += 1

def countearly(outcome,counts):
    rows = [tuple(map(int,line.split())) for line in open(counts)]
    assert [v[0] for v in rows] == list(range(len(rows)))
    print('through six',len(rows),*(sum(col) for col in list(zip(*rows))[3:]),flush=True)
    assert outcome.stat().st_size == 0

def eight():
    for a,F,H in records8():
        print(len(F),*a)
        for f,v in zip(F,H):
            print(v[0][1],*f,len(v),*(i for i,d in v))

def countlate(outcome,counts):
    print('eight',open(counts).readlines()[-1].strip(),flush=True)
    all_count = two_count = three_count = 0
    for k,X,a in reader(outcome):
        validate(X)
        all_count += 1
        if not determinant_ok(matrix(X),a):
            continue
        two_count += 1
        if odd(X,a,3):
            three_count += 1
    print('eight final tests',all_count,two_count,three_count,flush=True)
    assert three_count == 0

if __name__ == '__main__':
    solve('six',throughsix,countearly)
    solve('eight',eight,countlate)

