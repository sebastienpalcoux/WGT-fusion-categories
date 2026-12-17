"""Saturated neutral matrices for eight minima. F is stored by columns."""
from math import gcd
import itertools as it,math
from collections import Counter,defaultdict

def dot(a,b):return sum(x*y for x,y in zip(a,b))
ONE=(1,)*8
def rows8(r,b):
 v=[i for i in range(-11,12,2)]
 for a in it.combinations_with_replacement(v,8):
    if sum(a)==4>>b and dot(a,a)==(144-16*r)>>(2*b):
        yield a
# Hadamard columns with first entry +1 and row canonical under column order
def frame(r):
 def rec(F):
    if len(F)==r:
        yield tuple(F);return
    for i in it.combinations(range(1,8),3):
        v=(1,)+tuple(1 if x in i else -1 for x in range(1,8))
        if F[-1]<v or any(dot(u,v)for u in F):continue
        if any(tuple(u[j]for u in F)==tuple(u[j-1]for u in F)and v[j]>v[j-1]for j in range(1,8)):continue
        yield from rec(F+[v])
 yield from rec([ONE])

def enum(F,b):
 G=list(zip(*F));r=len(F)
 options=set()
 for v in rows8(r,b):
    options.update(it.permutations(v))
 opts=[sorted([v for v in options if all(dot(v,f)==(4>>b)*f[i]for f in F)])for i in range(8)]
 N=[[((144*(i==j)-16*dot(G[i],G[j]))>>(2*b)) for j in range(8)]for i in range(8)]
 def rec(A,Z):
    i=len(A)
    if i==8:
        yield tuple(A);return
    eq=[G[j]==G[j-1] and all(v[j]==v[j-1]for v in A)for j in range(8)]
    for v in Z[0]:
        if any(eq[j]and v[j]<v[j-1]for j in range(i+2,8)):continue
        U=[]
        for j,L in enumerate(Z[1:],i+1):
            L=[w for w in L if w[i]==v[j] and dot(v,w)==N[i][j]]
            if not L:break
            U.append(L)
        else:
            yield from rec(A+[v],U)
 yield from rec([],opts)

def canon(F,A):
    # Keep first all-ones column, allow permutations or sign changes of other high lines.
    d=defaultdict(list)
    for i in range(8):
        key=(A[i][i],tuple(sorted(A[i])))
        d[key].append(i)
    def rep(P):
        aa=tuple(A[i][j]for i in P for j in P)
        ff=tuple(sorted(tuple(f[i]*f[P[0]]for i in P) for f in F[1:]))
        return ff,aa
    return min(rep(sum(t,()))for t in it.product(*(it.permutations(v)for k,v in sorted(d.items()))))
def data():
  seen=set()
  for r in (1,3,5,7):
   for F in frame(r):
    for A in enum(F,1):
        key=canon(F,A)
        if key in seen:continue
        seen.add(key)
        yield F,A

def crt(a,b):
    return (a+32*((b-a)*23%35))%1120
def conv(R,F,J):
    # Solve all low congruences modulo 32 after eliminating the
    # unknown high h.  For delta=0 use 4h = t - 16z. For delta=1
    # use 4h = 4 + 8k. All 16z terms agree up to a common scalar
    # because every entry of every sign vector is odd.
    H=[[v-2*(i==j)for j,v in enumerate(t)]for i,t in enumerate(J)]
    Z=[f for r,f in zip(R,F)if r==0];O=[f for r,f in zip(R,F)if r==1]
    C=[[H[i][j]+sum(f[i]*f[j]for f in Z)for j in range(8)]+[-4*sum(f[i]for f in O)]for i in range(8)]
    D=[[8*f[i]for f in O]+([16]if Z else [])for i in range(8)]
    p=0
    while p<8 and p<len(D[0]):
        k,i,j=min((gcd(x,32),i,j)for i in range(p,8)for j,x in enumerate(D[i])if j>=p)
        if k==32:break
        C[p],C[i]=C[i],C[p];D[p],D[i]=D[i],D[p]
        for row in D:row[p],row[j]=row[j],row[p]
        inv=pow(D[p][p]//k,-1,32)
        C[p]=[x*inv%32 for x in C[p]];D[p]=[x*inv%32 for x in D[p]]
        for i in range(p+1,8):
            v=D[i][p]//k
            C[i]=[(x-v*y)%32 for x,y in zip(C[i],C[p])]
            D[i]=[(x-v*y)%32 for x,y in zip(D[i],D[p])]
        C[p]=[x*(32//k)%32 for x in C[p]]
        p+=1
    # Now modulo 35 use 4h = -t or 17t according to delta.
    U=[[H[i][j]+8*(i==j)+17*sum(f[i]*f[j]for f in O)-sum(f[i]*f[j]for f in Z)for j in range(8)]+[0]for i in range(8)]
    return tuple(tuple(crt(x,y)for x,y in zip(a,b))for a,b in zip(C,U))

def matrices():
    for i,(F,A) in enumerate(data()):
        r=len(F)
        for delta in (0,1):
            J=tuple(tuple((-1)**delta*x for x in row)for row in A)
            R=(delta,)*r
            D=conv(R,F,J)
            yield i,R,F,J,D
