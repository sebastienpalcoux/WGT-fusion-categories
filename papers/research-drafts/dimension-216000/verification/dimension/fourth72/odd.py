"""Ternary intersections at a block of odd minimum, and the
vanishing-exception test at a block of minimum valuation one.
The individual entries of K3/3 are represented in the basis 1, omega.
"""
from collections import Counter
from exception import projected, subsets

def entry(kind, Q, i, j):
    if kind == '9.5' and min(i,j) > 0 and (i < 3) != (j < 3):
        return (-1,-1) if (i-j) % 2 else (0,1)
    assert Q[i][j] % 2 == 0
    return Q[i][j] // 2, 0

def residue(kind, a, Q, X, Y):
    values = set()
    for i in Y:
        b = [sum(entry(kind,Q,i,j)[h] * a[j] for j in X) for h in range(2)]
        t = a[i] & -a[i]
        if any(x % t for x in b):
            return -1
        values.add((b[0]//t)%2 + 2*((b[1]//t)%2))
    return next(iter(values)) if len(values)==1 else -1

def check():
    count = Counter()
    for kind,a,Q,O,R,U in projected():
        for p in (5,7):
            if all(a[i] % p == 0 for i in R):
                continue
            for I in subsets([i for i in range(len(a)) if i not in R and a[i]%8]):
                def res(X,Y):
                    return residue(kind,a,Q,X,Y)
                pp,pf,fp,ff = res(R,R),res(R,I),res(I,R),res(I,I)
                if -1 in (pp,pf,fp,ff):
                    continue
                cancel = all(a[i] % p == 0 for i in range(len(a)) if i not in R)
                if not fp and all(a[i]%2 == 0 for i in I) and not cancel:
                    assert pp == pf == 1
                    count['one'] += 1
                if pf != fp:
                    continue
                if cancel:
                    count['cancel'] += 1
                elif pp == 0:
                    B = [i for i in range(len(a)) if i not in R and i not in I]
                    assert B and res(R,B)==0 and res(B,R)==1
                    count['contradiction'] += 1
                else:
                    assert kind in ('9.3','9.5') and pp==pf==ff==1
                    assert R == (0,) and len(I)==1 and len({x&-x for x in a})==1
                    count['split'] += 1
    print(dict(sorted(count.items())))
    assert (count['cancel'],count['contradiction'],count['split']) == (124,76,168)
    assert count["one"] == 368

if __name__ == '__main__':
    check()
