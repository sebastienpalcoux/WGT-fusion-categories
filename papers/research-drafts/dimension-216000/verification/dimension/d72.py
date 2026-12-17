#!/usr/bin/env python3
"""Orbit equations on the dyadic block through 72. Python 3.9+."""
from itertools import product
from collections import Counter

parts=((1,1,1,1),(1,1,2),(2,2),(4,))
D=tuple(sorted(3**a*5**b for a in range(3) for b in range(4) if a+b))
both=tuple(sorted(D+tuple(-d for d in D)))

def answers(order,values):
    """Choose degrees up to permutations of equal-sized orbits."""
    if not order:
        yield ()
        return
    for ds in answers(order[1:],values):
        for d in values:
            if len(order)>1 and order[0]==order[1] and d>ds[0]:break
            yield (d,)+ds

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def acceptable(m,n,scale,M,r,sign):
    """r is signed degree divided by 16/scale."""
    for i,x in enumerate(r):
        y=dot(M[i],r)
        odd=abs(x) if i<len(m) else abs(x)//2
        if y%(scale*scale*odd) or (y-scale*sign*x)%5:return False
    return True

def squares(m,n=()):
    """Complete the low square if homogeneous or with one high orbit of size one."""
    scale=4 if n else 2
    w=m+n
    k=len(w)
    M=[[0]*k for _ in w]
    if n:
        for i,b in enumerate(m):
            M[-1][i]=2*b
            M[i][-1]=2
    def rec(i):
        if i==len(m):
            yield tuple(tuple(u) for u in M)
            return
        lists=[]
        for j in range(i,len(m)):
            u,v=m[i],m[j]
            # Reciprocal product may not exceed the squared norm.
            lists.append([x for x in range(-4*scale,4*scale+1)
                          if (x-v)%2==0 and u*(x-v)%(2*v)==0
                          and u*x*x<=scale*scale*v])
        for tail in product(*lists):
            for j,x in enumerate(tail,i):
                M[i][j]=x
                M[j][i]=x*m[i]//m[j]
            if n and sum(M[i][:-1]): continue
            if all(sum(M[i][j]*M[j][l] for j in range(k))
                   ==scale*scale*(i==l) for l in range(i+1)):
                yield from rec(i+1)
    yield from rec(0)

def three(m,n):
    # With three high labels the low square is determined up to sign.
    if len(m)-len(n) not in (0,1):return
    rows=[[m]]
    for h in n[1:]:
        rows.append([r for r in product(*(range(-u,u+1,2) for u in m))
                     if all(h*(x-u)%(2*u)==0 for x,u in zip(r,m))
                     and sum(h*x*x//u for x,u in zip(r,m))==4])
    for B in product(*rows):
        if any(sum(4*x*y//u for x,y,u in zip(r,s,m))
               for j,r in enumerate(B) for s in B[:j]):continue
        R=[[b*r[i]//u for b,r in zip(n,B)] for i,u in enumerate(m)]
        for e in ((1,) if len(m)==len(n) else (-1,1)):
            M=[]
            for i,Ri in enumerate(R):
                row=[e*(4*(i==j)-dot(Ri,col)) for j,col in enumerate(zip(*B))]
                M.append(tuple(row+[2*y for y in Ri]))
            M+= [tuple(2*x for x in r)+(0,)*len(n) for r in B]
            yield tuple(M)

def solve(m,n):
    if not n:
        matrices=list(squares(m))
        for r in answers(m,D):
            if 9 not in r:continue
            for M in matrices:
                for sign in (-1,1):
                    if acceptable(m,n,2,M,r,sign):
                        yield M,r,sign
        return
    matrices=list(squares(m,n) if sum(n)==1 else three(m,n))
    if not matrices:return
    # Put the high label of degree 72 first, except possibly if in a pair.
    for low in answers(m,both):
        for t in ((0,1) if n==(1,2) else (0,)):
            if not t and dot(m,low)%72:continue
            for M in matrices:
                X=dot(M[len(m)+t][:len(m)],low)
                if X%144 or X%5 not in (2,3):continue
                sign=1 if X%5==2 else -1
                lists=[]
                for i,row in enumerate(M[len(m):]):
                    y=dot(row,low)
                    lists.append([2*x for x in ((9,) if i==t else D)
                                  if y%(16*x)==0 and (y-8*sign*x)%5==0])
                for high in product(*lists):
                    r=low+high
                    if acceptable(m,n,4,M,r,sign):
                        yield M,r,sign

def check():
    total=Counter()
    for n in [(),(1,),(1,1,1),(1,2)]:
        for m in parts:
            for M,r,sign in solve(m,n):
                d=tuple(x for a,x in zip(m+n,r) for _ in range(a))
                total[sum(n),tuple(sorted(map(abs,d)))]+=1
                if n:
                    assert sum(n)==1 and sorted(sign*x for x in d[:4])==[-45,-45,-45,-9]
                    j=next(k for k,x in enumerate(r) if abs(x)==9)
                    assert m[j]==1
                    for i in range(len(m)):
                        assert sign*M[i][j]==4*(i==j)-1
                else:
                    assert m in [(1,1,1,1),(1,1,2)]
                    assert r[0]==r[1]==9 and r[2]==r[-1] and r[2] in (45,225,1125)
                    H=tuple(tuple(sign*t for t in v) for v in M)
                    assert all(x==1 for v in H[:2] for x in v[:2])
                    e=H[0][2]//m[2]
                    assert abs(e)==1
                    for j in range(2,len(m)):
                        assert H[0][j]==m[j]*e and H[1][j]==-m[j]*e
    for item,count in sorted(total.items()): print(*item,count)
if __name__=='__main__':check()
