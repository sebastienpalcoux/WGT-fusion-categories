"""Reduction for two sparse primes with both digit sums one."""
from itertools import product
from math import prod
from project78 import project, barrier

cases=(((5,1),), 7), (((5,1),(7,1)),11), (((5,1),(7,2)),11)
T=300000001
N=41
H=4*2**77

def powerlift(b,p,t):
    """Representatives 0 <= e < phi(p^N) of b^e=t mod p^N."""
    target=pow(t,-1,p**N)
    values=[e for e in range(p-1) if pow(b,e,p)==target%p]
    modulus=p
    period=p-1
    for i in range(1,N):
        modulus*=p
        delta=pow(b,period,modulus)
        nxt=[]
        for e in values:
            y=pow(b,e,modulus)
            for k in range(p):
                if y==target%modulus:nxt.append(e+period*k)
                y=y*delta%modulus
        values=nxt
        period*=p
        if not values:break
    return values

def verify():
    for J,p in cases:
        q=13
        P,Q=barrier(p,T),barrier(q,T)
        K=prod(s for s,j in J)
        small=project(J,((p,1,1,N),(q,1,1,N)),60,38)
        print(J,p,P,q,Q,'finite list',small)
        assert not small
        for r,s,S in ((p,q,Q),(q,p,P)):
            for u,v,f in ((2,3,60),(3,2,38)):
                best=[]
                for y,a,e in product((-1,1),range(2,f),range(3,S,2)):
                    best.extend(powerlift(v,r,y*K*u**a*s**e))
                m=min(best,default=None)
                print('large',r,'small',s,'base',v,'least',m)
                assert m is None or m>H
if __name__=='__main__':verify()
