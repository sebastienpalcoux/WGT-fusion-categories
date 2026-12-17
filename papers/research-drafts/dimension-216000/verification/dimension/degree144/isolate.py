"""Residual degree lists if an extreme dyadic vacuum vector is odd-fixed."""
from itertools import combinations,product
from collections import Counter
from math import gcd
m=11025
D=[d for d in range(2,4*m+1) if (4*m)%d==0 and
   sum(d%p==0 for p in (2,3,5,7))>=2 and d not in (6,10,18,50)]

def subsets(L):
    A=Counter(L)
    for v in product(*(range(n+1) for n in A.values())):
        yield [x for x,k in zip(A,v) for _ in range(k)]

def lists(A,total,j=0):
    if not total:
        yield []
    for i in range(j,len(A)):
        cost,d,k=A[i]
        if cost>total:break
        for L in lists(A,total-cost,i):
            yield [(d,k)]+L

def weight(L):
    return sum(k*k for d,k in L)

def pairing(L):
    return sum(k*d for d,k in L)

def permitted(L,p,r):
    low=[(d,k) for d,k in L if d%p]
    high=[] if p==3 else [(d,k) for d,k in L if d%p==0 and d%(p*p)]
    for A in subsets(low):
        if (r-pairing(A))%p:continue
        if not A and any(d%p==0 and k%p for d,k in L):continue
        if p==3 and r*r>11*weight(A):continue
        for H in subsets(high):
            if (r-pairing(A+H))%(p*p):continue
            if p*weight(H)>r*r+weight(A):continue
            if p>3 and weight(H)==1 and p==r*r+weight(A):
                if all(d%3==0 for d,k in A):continue
            yield A,H

def run(c,t):
    k0=1 if t==1 else c-1
    r=c-k0
    total=r*(m*k0-t)
    A=sorted((m*k*k-t*k*d,d,k) for d in D for k in range(-8,9)
             if k%(d&-d)==0 and (k//(d&-d))%2
             and (d-t*m*k)%c==0 and 0<m*k*k-t*k*d<=total)
    counts=[0]*5
    for L in lists(A,total):
        counts[0]+=1
        if any(gcd(d,e)==1 for (d,k),(e,l) in combinations(L,2)):continue
        counts[1]+=1
        for i,p in enumerate((3,5,7),start=2):
            options=list(permitted(L,p,r))
            if not options:break
            counts[i]+=1
            if p==3:
                assert all(A and all(d%35==0 for d,k in A) for A,H in options)
    print(c,t,len(A),counts)
    assert not counts[-1]
if __name__=='__main__':
    for c in (8,16):
        for t in (1,-1):
            run(c,t)
