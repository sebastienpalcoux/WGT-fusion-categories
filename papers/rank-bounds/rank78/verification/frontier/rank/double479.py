"""At two sparse primes, simultaneous lower bounds or large valuations."""
from collections import defaultdict
from math import prod, gcd
from functools import cache
from itertools import product,combinations_with_replacement
from bisect import bisect_left
from project78 import ceiling,allowed,barrier
from powers78 import exponents

# (J,p,q,C), C is the upper digit sum at p and q has digit sum one.
cases=(
    ({7:2},5,11,3),({7:1},5,13,2),({7:2},5,13,3),
    ({5:1},7,13,2),({5:1},7,17,1),({5:1},11,13,1),
    ({5:1,7:2},11,17,1),
)
N=51
U,V=60,38
T=300000001

def coeff(r,C):
    terms=[0]+[r**i for i in range(0,50,2)]
    return (1+sum(t) for t in combinations_with_replacement(terms,C-1))

@cache
def high(r,s,K,C,E):
    index,m=exponents(r)
    ans=[]
    for x,y,H in ((2,3,U),(3,2,V)):
        u=index(y)
        h=gcd(m,u)
        L=m//h
        inv=(-pow(u//h,-1,L))%L
        by=defaultdict(set)
        for sign,a,e in product((-1,1),range(2,H),range(3,E,2)):
            z=index(sign*K)+a*index(x)+e*index(s)
            by[z%h].add(z//h*inv%L)
        by={i:sorted(t) for i,t in by.items()}
        least=L
        for c in coeff(r,C):
            z=index(c)
            b=by.get((-z)%h)
            if not b:continue
            w=(-(z//-h)*inv)%L
            j=bisect_left(b,L-w)
            if j==len(b):j=0
            least=min(least,(w+b[j])%L)
        ans.append(least)
    return tuple(ans)

def digit(p,e,c):
    H=0
    for i in range((e-1)//2):
        c,b=divmod(c,p*p)
        if i==0 and not b:return 0
        H+=b
    return H if not c else 0

@cache
def low(J,p,q,C):
    """Both sparse exponents below 51. First match CRT outside p."""
    K=prod(r for r,j in J)
    matches=[]
    for e,f in product(range(3,N,2),repeat=2):
        P,Q=p**e,q**f
        W=K*P*Q
        A=max(U,ceiling(3**(V-1),W,J,2))
        B=max(V,ceiling(2**(U-1),W,J,3))
        M=K*Q
        by=defaultdict(list)
        z,t=pow(4,-1,M),pow(2,-1,M)
        for a in range(2,A):
            by[z].append((a,1))
            by[M-z].append((a,-1))
            z=z*t%M
        z=(sum(j*(W//r) for r,j in J)+K*P)*9%M
        for b in range(2,B):
            for a,sign in by.get(z,()):
                if a>=U and b>=V:continue
                c=pow(sign*K*Q*2**a*3**b,-1,P)
                d=digit(p,e,c)
                if d and d<=C and allowed(W,J,(P,Q),a,b):
                    matches.append((a,b,e,f,d))
            z=z*3%M
    return tuple(matches)

def verify():
    for J,p,q,C in cases:
        K=prod(J)
        E,F=barrier(p,T),barrier(q,T)
        A=high(p,q,K,C,F)
        B=high(q,p,K,1,E)
        assert min(*A,*B)>2**75
        L=low(tuple(J.items()),p,q,C)
        assert not L
        print(J,p,q,C,E,F,A,B,L,flush=True)
if __name__=='__main__':verify()
