"""Ternary exception test at degrees of dyadic valuation one or two.
Uses the projected() list of rank8.py with the three-neutral rank-nine
case also included at dyadic valuations zero and one.
"""
from itertools import combinations, combinations_with_replacement

T = [a for a in range(-19600, 19601) if abs(a) >= 4 and 19600 % a == 0]
P = {a for a in T if a%8 and (a%5 == 0 or a%7 == 0)}


def ternary():
    """Signed neutral-orbit degrees, sizes, neutral and active rows."""
    for t in T:
        if t < 0 or t%35:
            continue
        opts = [a for a in T if t%a == 0 and (t//a-1)%3 == 0]
        for f in (3, 4):
            B = [[3*(i==j)-1 for i in range(f)] for j in range(f)]
            for deg in combinations_with_replacement(opts, f):
                if sum(deg) == (f-3)*t:
                    yield '6.'+str(f), deg, (1,)*f, B, t, (-1,)*f
    for u in T:
        if u < 0:
            continue
        for v,w in combinations_with_replacement(T,2):
            if (u-v)%(3*w) or (u-w)%(3*v) or (2*(v+w))%u:
                continue
            t = v+w-u
            if t in T and t%35 == 0:
                yield '9.5', (u,v,w), (1,2,2), \
                    ((1,2,2),(1,2,-1),(1,-1,2)), t, (1,-1,-1)
    for u in T:
        if u>0 and u%8:
            yield '9.3', (u,u), (1,2), ((1,2),(1,2)), None, None

def subsets(seq):
    for n in range(1,len(seq)+1):
        yield from combinations(seq,n)

def projected():
    """Choose R=P_2 intersected with the ternary block, in neutral orbits."""
    for kind,deg,width,B,t,row in ternary():
        n = len(deg)
        for sel in subsets([i for i in range(n) if deg[i] in P]):
            u = [sum(b[j]*deg[j] for j in sel) for b in B]
            if any(y%(x&-x) for x,y in zip(deg,u)):
                continue
            if len({u[i]//(deg[i]&-deg[i])%2 for i in sel})>1:
                continue
            if t and sum(row[j]*deg[j] for j in sel) % (t&-t):
                continue
            # Repeat on individual coordinates.
            O = [i for i in range(n) for _ in range(width[i])]
            Q = [[2*B[i][j]//width[j] for j in O] for i in O]
            R = tuple(j for j,i in enumerate(O) if i in sel)
            yield kind, [deg[i] for i in O], Q, O, R, [u[i] for i in O]


def check():
    for kind,a,Q,O,R,U in projected():
        for p in (5,7):
            if all(a[j]%p==0 for j in R):
                continue
            for i,x in enumerate(a):
                if i not in R and x%8 in (2,4,6):
                    assert abs(x)==4 or x%(35//p)==0

if __name__ == '__main__':
    check()
