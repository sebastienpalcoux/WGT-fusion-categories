#!/usr/bin/env python3
"""Marked triples in the ordinary table at 12*54000^2. Exact arithmetic."""
from itertools import product, combinations_with_replacement
from functools import lru_cache

def semidefinite(A):
    """Exact Schur complements, scaled by the positive pivot."""
    while A:
        a, u = A[0][0], A[0][1:]
        if a < 0 or (a == 0 and any(u)):
            return False
        if not a:
            A = [b[1:] for b in A[1:]]
        else:
            A = [[a*b - x*y for b,y in zip(row[1:],u)]
                 for row,x in zip(A[1:],u)]
    return True

def spectrum(r,g,h,M,Z,c,B):
    """Use the weighted matrix of K on e0, f_i and y_i."""
    n = len(r)
    weights = [1] + [3*t for t in r] + [6*t for t in r]
    W = [[B] + [4*t*v for t,v in zip(r+r,g+h)]]
    for i,row in enumerate(M):
        W.append([4*r[i]*g[i]] + [24*r[i]*x for x in row] + [0]*n)
    for i,row in enumerate(Z):
        W.append([4*r[i]*h[i]] + [0]*n + [48*r[i]*x for x in row])
    for sign,bound in [(1,16),(-1,32 if c else 16)]:
        if not semidefinite([[sign*x + (bound*t if i==j else 0)
                             for j,x in enumerate(row)]
                            for i,(t,row) in enumerate(zip(weights,W))]):
            return False
    return True

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

@lru_cache(None)
def matrices(r,o,v,t,c):
    # t is 3 on f, 6 on y. The vacuum entry per orbit is 4*r_i*v_i.
    n = len(r)
    L = [[0]*n for _ in r]
    output = []
    def rec(i):
        if i == n:
            output.append(tuple(map(tuple,L)))
            return
        for tail in product(range(-2,4+c), *([range(-4,5)]*(n-i-1))):
            if t==3 and any(x and o[i]!=o[j] for j,x in enumerate(tail,i)):
                continue
            if t==6 and any(x%2 and r[j]==2 for j,x in enumerate(tail,i)):
                continue
            if t==6 and (tail[0]-r[i])%2:
                continue
            for j,x in enumerate(tail,i):
                if x*r[i]%r[j]:
                    break
                L[i][j] = x
                L[j][i] = x*r[i]//r[j]
            else:
                # diagonal of (L-cI)^2 including the vacuum contribution
                cost = sum(L[i][j]*L[j][i] for j in range(n)) + c*(1-2*tail[0])
                if 4*t*cost + r[i]*v[i]**2 <= 4*t*(2+c)**2:
                    rec(i+1)
    rec(0)
    return tuple(output)

@lru_cache(None)
def z_index(r,o,h,c):
    out = {}
    for Z in matrices(r,o,h,6,c):
        key = tuple(x%3 for row in Z for x in row)
        out.setdefault(key,[]).append(Z)
    return out


def cases():
    for r in [(1,),(2,),(1,1),(1,2),(1,1,1)]:
        n = len(r)
        for k in product([(3,1),(-3,-1),(1,-3),(-1,3)],repeat=n):
            if any(r[i]==r[i+1] and k[i]>k[i+1] for i in range(n-1)):
                continue
            w = sum(16*t*(p*p+2*q*q) for t,(p,q) in zip(r,k))
            if w >= 576:
                continue
            g = tuple(p+2*q for p,q in k)
            h = tuple(2*(p-q) for p,q in k)
            for o in product([-1,1],repeat=n):
                for c in [0,1]:
                    budget = (16+8*c)**2-w
                    if budget <= 0:
                        continue
                    for M in matrices(r,o,g,3,c):
                        key = tuple(x%3 for row in M for x in row)
                        zs = z_index(r,o,h,c).get(key,())
                        if not zs:
                            continue
                        for inc in product([0,1],repeat=n):
                            # u=number of marked positions in U per triple,
                            # d=difference of the singleton and pair indicators.
                            u = [b*(1 if s<0 else 2) for s,b in zip(o,inc)]
                            d = [-s*b for s,b in zip(o,inc)]
                            R = 8*dot(M[0],u)*o[0]%5
                            if not R or any((8*dot(row,u)-s*R)%5
                                            for row,s in zip(M,o)):
                                continue
                            inside, outside = set(), set()
                            excess = 0
                            for l,(p,q),s,m,b in zip(r,k,o,M,inc):
                                for j,x,a in [(-s,p,1),(s,q,2)]:
                                    value = (4*x+8*sum(m))%5
                                    if b and j==1:
                                        inside.add(value)
                                        excess += 4*l*x*a
                                    else:
                                        outside.add((j*R%5,value))
                            if len(inside)!=1:
                                continue
                            N = inside.pop()
                            choices = []
                            for j,a,e in product([-1,1],[0,1],[0,1]):
                                pair = ((4*j+16*e*a)%5,(4*j+16*e)%5)
                                if (pair==(R,N) if a else pair in outside):
                                    choices.append((j,a,e))
                            for Z in zs:
                                if any((2*x+8*dot(row,d)+2*s*R)%5
                                       for x,row,s in zip(h,Z,o)):
                                    continue
                                for B in range(-15,33,2):
                                    left = budget-(B-8*c)**2
                                    if left<0 or not spectrum(r,g,h,M,Z,c,B):
                                        continue
                                    for count in range(1+(min(4,left//64) if c else 0)):
                                        for G in combinations_with_replacement(choices,count):
                                            if (B+excess+16*sum(j*a for j,a,e in G)-R)%5:
                                                continue
                                            if (B+16*sum(j for j,a,e in G)-N)%5:
                                                continue
                                            yield r,k,o,c,inc,R,N,B,M,Z,G

if __name__=='__main__':
    res=list(cases())
    for row in res:
        print(row)
    assert res==[((1,),((1,-3),),(-1,),1,(1,),4,0,15,((2,),),((-1,),),())]

