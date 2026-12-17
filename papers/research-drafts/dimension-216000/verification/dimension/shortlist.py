"""Independent integer check on the size estimates in the shortlist.

Uses the exponent restrictions from the preceding propositions, leaving
the four-prime valuation-five results and final case exclusions separate.
Pass a different strict cutoff on the command line for exploration.
"""
from itertools import combinations
from math import prod, isqrt
import sys

B0=216000**2

def primes(n):
    return [i for i in range(2,n+1) if all(i%f for f in range(2,isqrt(i)+1))]

def exponent_vectors(p,start,mult,limit):
    left=prod(q**a for q,a in zip(p,start))*mult
    def visit(i,m,a):
        if i==len(p):
            if m<limit:
                yield m,a
            return
        t=start[i]
        while m<limit:
            yield from visit(i+1,m,a+(t,))
            t+=1
            m*=p[i]
    yield from visit(0,left,())

def three(limit,mode):
    # All exponents in M start at five, so the largest prime is at most
    # the integer fifth root of (limit-1)/6^5.
    last=2
    while (6*last)**5<limit:
        last+=1
    for p in combinations(primes(last),3):
        if mode=='positive' and p[0]!=2: continue
        start=[8 if q==2 else 6 if q==3 else 5 for q in p]
        for M,(a,b,c) in exponent_vectors(p,start,1,limit):
            if p[1] in (5,7) and b==5: continue
            if p[0]==5 and a==5:continue
            if p==(2,3,5) and c==5 and (
                 a<=11 and b<=11 or a<=13 and b<=9 or a<=17 and b<=7):
                continue
            if p==(2,3,7) and c==5 and a<=13 and b<=9:continue
            if p==(2,3,7) and a in (8,9) and b<=7:continue
            if p[0]==2 and a in (8,9) and p[-1]>=11:continue
            yield M

def four(limit,mode):
    last=isqrt(isqrt(limit-1))//30
    for p in combinations(primes(last),4):
        if mode=='positive' and p[0]!=2:continue
        start=[5 if q==2 else 4 for q in p]
        for M,e in exponent_vectors(p,start,1+(mode=='positive'),limit):
            if p[0]==2 and e[0]==5 and 4 in e[1:]:
                if mode=='ordinary' or (p==(2,3,5,7) and max(e[1:])<=5):
                    continue
            yield M

if __name__=='__main__':
    B=int(sys.argv[1]) if len(sys.argv)>1 else B0
    print("Strict cutoff",B)
    for mode in ('ordinary','positive'):
        t=sorted(three(B,mode))
        f=sorted(four(B,mode))
        print(mode, 'three',t,'four',f)
        if B==B0:
            assert t==[i*54000**2 for i in [1,2,3,4,5,6,8,9,10,12,15]]
            assert f==[i*88200**2 for i in ([1,2,3,4,5] if mode=='ordinary' else [2,4])]
    print("End of shortlist.")

