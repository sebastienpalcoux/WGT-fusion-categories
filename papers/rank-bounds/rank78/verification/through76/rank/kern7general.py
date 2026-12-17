"""Four primes with the doubled seven and one more packet."""
from itertools import product
from math import gcd,lcm
from collections import defaultdict
from pairs import centered

PAIRS = {(3,11):600,(3,13):620,(5,11):310,(5,13):300,(11,5):120,
         (13,5):0,(17,5):0,(13,11):0,(19,11):600}

def test(r,q,N):
    t=2 if r<=5 else 1
    L=16*r**t*gcd(2**N-1,r**N-1)
    assert L%(7*q)==0 and (2**N-1)%r**t==0 and (r**N-1)%16==0
    assert 2*16>max(q,7) and 2*r**t>max(q,7)
    n=0
    out=[]
    for moving in range(3):
        A=[];B=[];C=defaultdict(list)
        for u in range(1,N+t):
            d=q*r**u
            k=centered((-1-int(moving==0))*d,7)
            if abs(k)==1 and 2*r**u>7:A.append((k*d%L,u,k))
        for v in range(2,N+4):
            d=q*2**v
            k=centered((-1-int(moving==1))*d,7)
            if abs(k)==1 and (k*d-1)%r==0:B.append((k*d%L,v,k))
        for a,b in product(range(2,N+4),range(1,N+t)):
            d=2**a*r**b
            k=centered((-1-int(moving==2))*d,7)
            if abs(k)!=1 or (d-k)%q:continue
            if 2*min(2**a,r**b)<=max(q,7):continue
            C[k*d%L].append((a,b,k))
        for x,y in product(A,B):
            for z in C.get((1-x[0]-y[0])%L,()):
                out.append((moving,x[1:],y[1:],z))
        n+=len(A)*len(B)
    assert n == PAIRS[r,q] and not out
    return out
def verify():
    for r,q in PAIRS:
        test(r,q,lcm(60,r-1,q-1))
    print("Doubled seven with one more packet    pairs", len(PAIRS), "    survivors 0")

if __name__=='__main__':
    verify()
