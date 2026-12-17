"""Unbounded odd-exponent certificate for positive v_2(M)=7.

Run python3 family6.py path/to/dyadic6.py path/to/dyadic6
using the original pre-degree checker and a binary from dyadic6.cpp.
All additional calculations are Python integer operations.
"""
from collections import Counter
import importlib.util
from itertools import product
from math import gcd
from pathlib import Path
from subprocess import Popen, PIPE
import sys


def census(base, binary):
    """Original search stopping immediately before bounded degrees."""
    spec = importlib.util.spec_from_file_location('dyadic6', base)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    result = []
    print('n N R b J K')
    for n in (4, 8):
        for N in range(3, 17-n//4):
            if (n+4*N)%8:
                continue
            counts = Counter()
            with Popen([binary, str(n), str(N)], stdout=PIPE) as proc:
                for G in module.graphs(proc.stdout):
                    counts['R'] += 1
                    for v in module.combos(G):
                        counts['b'] += 1
                        if not module.subsets(*v):
                            continue
                        counts['J'] += 1
                        for K in module.matrices(v):
                            counts['K'] += 1
                            result.append((v,K))
                assert proc.wait()==0
            print(n,N,*[counts[k] for k in ('R','b','J','K')],flush=True)
    assert len(result)==117
    return result


def sweep(v, K, p, limit, counts):
    """Enumerate successive powers of p. The other prime is bounded."""
    (n,h,t,m,x,R), l,a,b = v
    r = len(l)
    assert n==4 and len(K)==r+t
    A = range(r,r+h)
    B = [r+j for j in range(h,t) if x[j]]
    mixed = [r+j for j in range(h,t) if not x[j]]
    odd = range(1,r)
    assert sum(m[i-r]==1 for i in B)<5
    lower_B = {i:1+(m[i-r]==1) for i in B}
    bounded = A if p==5 else B
    varying = B if p==5 else A
    q = 15//p

    def permitted(i,k):
        if i in A:
            return k%5 == x[i-r]%5
        return k%3 == x[i-r]%3

    def bounded_choices(i):
        lo = 3 if p==5 else lower_B[i]
        hi = limit-1 if p==5 else limit
        return [2*s*q**a for a in range(lo,hi+1) for s in (-1,1)
                if permitted(i,s*q**a)]

    pool = {i:[s*(1 if i<r else 2)*q**a
               for a in range(1,limit+1) for s in (-1,1)]
            for i in [*odd,*mixed]}

    def choices(i, power):
        if i in pool:
            return pool[i]
        if p==3 and power<27:
            return []
        if p==5 and power<5**lower_B[i]:
            return []
        return [2*s for s in (-1,1) if permitted(i,s*power)]

    def search(U, power):
        # Unknown entries, at indices U, are multiples of 'power'.
        # z = K times the vector of assigned entries, zeros elsewhere.
        counts['nodes'] += 1
        if any(z[j]%power for j in U):
            return
        if not U:
            counts['leaves'] += 1
            assert any(z[i]%(64*d//gcd(d,2)) for i,d in assigned.items())
            return

        # No unbounded run of empty layers can pass this test.
        if not any(z[i] for i in U):
            assert len(U)==1
            i = U[0]
            if K[i][i]:
                assert 0 < abs(K[i][i])*(1 if i<r else 2) < 64
                counts['diagonal'] += 1
            else:
                assert any(not K[j][i] and z[j]%(64*d//gcd(d,2))
                           for j,d in assigned.items())
                counts['closed'] += 1
            return

        if any(z[j]%(64*d//gcd(d,2)) and not any(K[j][i] for i in U)
               for j,d in assigned.items()):
            return
        lists = [[0]+choices(i,power) for i in U]
        for values in product(*lists):
            W = []
            add = []
            for i,d in zip(U,values):
                if d:
                    add.append((i,d*power))
                else:
                    W.append(i)
            if any((z[j]+sum(K[j][i]*d for i,d in add))%(power*p)
                   for j in W):
                continue
            for i,d in add:
                assigned[i] = d
                for j,row in enumerate(K):
                    z[j] += row[i]*d
            search(W,power*p)
            for i,d in add:
                del assigned[i]
                for j,row in enumerate(K):
                    z[j] -= row[i]*d

    for values in product(*(bounded_choices(i) for i in bounded)):
        assigned = {0:1, **dict(zip(bounded,values))}
        z = [sum(row[j]*d for j,d in assigned.items()) for row in K]
        counts['initial'] += 1
        search([*odd,*mixed,*varying],p)


def verify(result,p,limit):
    c = Counter()
    for v,K in result:
        sweep(v,K,p,limit,c)
    print(p,2*limit+1,*[c[k] for k in ('initial','nodes','leaves','diagonal','closed')],flush=True)


if __name__=='__main__':
    assert __debug__, 'Run with assertions enabled'
    result = census(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
    print('unbounded-prime other-valuation-bound initial nodes complete nonzero-diagonal closed-row')
    verify(result,5,5)
    verify(result,3,5)
