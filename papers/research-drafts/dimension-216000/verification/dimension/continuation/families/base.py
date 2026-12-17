"""Cofactor index for an odd prime of exact exponent two."""
from math import gcd,prod,isqrt
from collections import Counter
R=isqrt(216000**2 - 1)
def powers(limit):
    f=[[] for _ in range(limit+1)]
    for p in range(2,limit+1):
        if not f[p]:
            for v in range(p,limit+1,p):
                a=p
                while v%(p*a)==0:a*=p
                f[v].append((p,a))
    return f
F=powers(R)
P=[p for p in range(5,R+1) if F[p]==[(p,p)]]
def primes_for(m):
    power=sorted([a for _,a in F[m]],reverse=True)
    if len(power)<3:return
    n=2*prod(power[2:])
    for p in P:
        if p>=n:return
        if m%p: yield p
if __name__=='__main__':
    K=Counter();nom=[]
    for m in range(1,R+1):
        vals=list(primes_for(m))
        K[len(F[m])]+=len(vals)
        if vals:nom.append((vals[-1],m))
    print(K,sum(K.values()),len(nom),max(nom))
