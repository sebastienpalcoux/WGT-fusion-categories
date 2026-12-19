"""Finite arithmetic for the Lyons group argument.
Python 3.11+ with assertions enabled. No external packages.
Table inputs: ATLAS / GAP CTblLib 1.3.11, ordinary Ly, as stated
in the manuscript. These inputs are external to the check.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, prod

factors = {2:8, 3:7, 5:6, 7:1, 11:1, 31:1, 37:1, 67:1}
order = prod(q**e for q,e in factors.items())
assert order == 51765179004000000
params = {31:(1,5), 37:(1,2), 67:(1,3), 11:(6,2), 7:(24,1)}
# q -> (m,k) in the notation of the paper.
assert all(order % (p*m) == 0 and (p-1)%k == 0 for p,(m,k) in params.items())


def res(x, p):
    return (x+p//2)%p-p//2


def shifts(q):
    _, k = params[q]
    r = (q-1)//k
    if k == 1:
        yield 0, r
        return
    for b in range(-r if k>2 else 0, r+1):
        room = r-1-2*b-k*b*b
        if room >= 0:
            yield b, room


def allowed(d, v):
    # v=0 denotes the special orbit at 31.
    for q in (37,67):
        if d % q == 0:
            continue
        _, k = params[q]
        r = (q-1)//k
        t = abs(res(d,q))
        if (5 if v==0 else 1)*t*t <= r-1:
            continue
        if (v and k*v*v<=5 and
            any(abs(res(r*(1+k*b),q)) == t for b,_ in shifts(q))):
            continue
        return False
    return True


def options():
    seqs = [[p**i for i in range(e+1)] for p,e in factors.items() if p!=31]
    signed = [s*prod(v) for v in product(*seqs) for s in (-1,1)]
    C = {v:[x for x in signed if x%31==v and allowed(abs(x),v)
            and (x>=v*120064 or x<=-v*4997664)] for v in (1,2)}
    Z = {b:[z for z in signed if (z-6*(1+5*b))%31==0 and allowed(abs(z),0)
            and (z<=-43110144 or z>=4*43110144)] for b in (0,-1)}
    assert [len(C[1]),len(C[2]),len(Z[0]),len(Z[-1])] == [215,159,109,109]
    return C,Z


@cache
def pair_ok(x,y):
    threshold = 31*prod(q for q in (37,67) if x%q and y%q)
    return 2*gcd(x,y) > threshold


def ok(seq):
    return all(pair_ok(x,y) for x,y in combinations(seq,2))


def first_lists():
    C,Z = options()
    assert list(shifts(31)) == [(-1,2),(0,5)]
    # Residual norm 2 or 5 represented as two squares.
    for b, first in ((-1,C[1]),(0,C[2])):
        for z in Z[b]:
            for x in first:
                y = (1+5*b)*z-1-x*res(x,31)
                if y in C[1] and (b==0 or x<=y) and ok((z,x,y)):
                    yield b,z,(x,y)
    # Residual norm 5 represented as five unit squares. Sort odd
    # entries first. If z is even, at least one entry has to be odd.
    X = sorted(C[1],key=lambda x:(x%2==0,x))
    n = len(X)
    pairs = {}
    for z in Z[0]:
        for i,x in enumerate(X):
            if not (x%2 or z%2):
                break
            if not pair_ok(x,z):
                continue
            for j in range(i,n):
                y = X[j]
                if pair_ok(x,y) and pair_ok(y,z):
                    pairs.setdefault(z-1-x-y,[]).append((z,i,j))
    for l,u in enumerate(X):
        for v,w in combinations_with_replacement(X[l:],2):
            for z,i,j in pairs.get(u+v+w,()):
                if j <= l and ok((z,X[i],X[j],u,v,w)):
                    yield 0,z,tuple(sorted((X[i],X[j],u,v,w)))


def intersections(row,q):
    b,z,C = row
    assert b == 0 and len(C) == 5
    # First coordinate is a 31-special, remaining ones are constants.
    ds = [abs(t) for t in (z,)+C]
    coefs = [-z//abs(z)] + [x//abs(x) for x in C]
    assert sum(d*v for d,v in zip(ds,coefs)) == -1
    m,k = params[q]
    P,r = order//(q*m),(q-1)//k
    # At most one exceptional orbit can be in the intersection.
    special = [()]
    if k>1:
        special += [I for I in combinations(range(1,6),k)
                    if len({ds[i] for i in I})==1]
    for a in range(-m,m+1):
        if not a or m%a or a%q!=1 or a==-m:
            continue
        for h,room in shifts(q):
            for I in special:
                if I:
                    d = ds[I[0]]
                    s = 1 if (d-r*(1+k*h))%q == 0 else -1
                    if (s*d-r*(1+k*h))%q or a*P%d:
                        continue
                opts = []
                for i,d in enumerate(ds):
                    if i in I:
                        opts.append([-F(s*(1+k*h),k)])
                        continue
                    t = res(d,q)
                    v = [0] if m!=1 or not d%q else []
                    if t and t*t<=room and a*P*t%d==0:
                        v.append(t)
                    opts.append(v)
                for T in product(*opts):
                    if sum(t*v for t,v in zip(T,coefs)) != -1:
                        continue
                    if sum(t*t*(5 if i==0 else 1)
                           for i,t in enumerate(T) if i not in I) <= room:
                        yield a,T


def main():
    S = list(first_lists())
    assert len(S) == len(set(S)) == 129
    assert all(b==0 and len(C)==5 for b,z,C in S)
    print("31",len(S))
    for q,count in ((37,90),(67,66),(11,8),(7,2)):
        S = [row for row in S if any(intersections(row,q))]
        print(q,len(S))
        assert len(S)==count
    first = (0,-43110144,(-115660224,-4997664,120064,120064,77307615))
    second = (0,-43110144,(-117920000,-4997664,120064,2379840,77307615))
    assert set(S) == {first,second}
    print(*S,sep="\n")
    assert set(intersections(first,7)) == {
        (a,(0,1,0,0,0,0)) for a in (-6,8)}
    _,z,C = first
    U = -C[0]
    for prime,a in ((2,-6),(3,8)):
        sums = [1+sum(x*s for x,s in zip((-z,)+C,V))
                for V in product((0,1),repeat=6) if V[1]==0]
        assert all(x%(prime**factors[prime]) for x in sums)
        A = abs(a)*order//168
        assert A%U==0 and A%prime==0 and (A//U)%prime!=0
    assert second[2].count(120064)==1
    # The two character rows of degree 120064 are interchanged
    # by E(11) -> E(11)^2 on the indicated column.
    exps = {1,3,4,5,9}
    assert {2*x%11 for x in exps} == set(range(1,11))-exps
    print("Lyons checks passed")


if __name__ == '__main__':
    main()
