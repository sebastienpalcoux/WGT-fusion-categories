"""The square-free odd factors outside two, three and the sparse prime."""
if not __debug__: raise RuntimeError("Enable assertions")
from collections import defaultdict
from itertools import product
from math import gcd

def low_alpha(q,r):
    for a in range(2,6):
        K=2**a*5*r
        for g in range(3,40,2):
            P=q**g
            bound=(2**a*5*P)**(r-2)
            b=9
            while b<bound:
                W=b*K
                for s in (-1,1):
                    assert (W-s)%P or (W*P//r-s)%r
                b*=3
        for s in (-1,1):
            B=[b for b in range(q-1) if (K*3**b-s)%q==0]
            n=q-1
            for i in range(2,41):
                B=[b+j*n for b,j in product(B,range(q))
                      if (K*pow(3,b+j*n,q**i)-s)%q**i==0]
                n*=q
            assert all(b>2**80 for b in B)
    print(q,r,'small two-exponents excluded')

def lift(q,r,n,previous,old=60):
    P=(2,3,q)
    H=(4,2 if n==60 else 3,2 if n%q==0 else 1)
    W=q**H[2]*2**4*3**H[1]*gcd(*(p**n-1 for p in P))
    assert W%q==0 and all(pow(p,h+n,W)==pow(p,h,W) for p,h in zip(P,H))
    states={(None,)*3} if previous is None else previous
    D=(-5*r,-r,-5,5,r,5*r)
    def exps(u,i):
        if u is None:return range(1,n+H[i])
        if u<(4,2 if old==60 else 3,1)[i]:return (u,)
        return range(u,n+H[i],old)
    def evens(x):
        u,v,c=x if x else (None,None,None)
        for a,b,f in product(exps(u,0),exps(v,1),(c,) if c else D):
            z=f*pow(2,a,W)*pow(3,b,W)%W
            if (2*z+1)%q==0:
                yield z,(a,b,f)
    result=set()
    for X,Y,Z in states:
        odd=defaultdict(list)
        u,c=X if X else (None,None)
        for a,f in product(exps(u,2),(c,) if c else D):
            if a%2==0 or (a==1 and a<H[2]):continue
            x=f*pow(q,a,W)%W
            odd[(-1-x)%W].append((a,f))
        even=defaultdict(list)
        for z,t in evens(Z):
            even[z].append(t)
        for y,m in evens(Y):
            for residual,first in odd.items():
                for j,t in product(first,even.get((residual-y)%W,())):
                    if previous is None and m>t:continue
                    if gcd(j[1],m[2])>1 and gcd(j[1],t[2])>1:
                        result.add((j,m,t))
    print(q,r,'period',n,'modulus',W,'states',len(result))
    return result

def verify():
    for q,r in ((7,11),(11,7),(13,7)):
        low_alpha(q,r)
        S=lift(q,r,60,None)
        S=lift(q,r,180,S)
        assert not lift(q,r,q*180,S,180)

if __name__=='__main__':verify()
