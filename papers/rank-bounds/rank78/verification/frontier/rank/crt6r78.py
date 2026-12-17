"""Sparse exponent residues for sq:crt6r78. Integer arithmetic only."""
from itertools import product
from math import lcm, prod

cases=((5,7,{13:1}), (5,13,{7:1}), (5,13,{7:2}), (5,17,{7:1}),
       (5,17,{7:2}), (7,17,{5:1}), (11,13,{5:1}), (11,0,{7:2,13:1}))
counts=(36,12,12,1728,1728,576,900,60)

def check(case,p,q,J):
    primes=[p,*([q] if q else []),*J]
    L=lcm(*(t-1 for t in primes))
    def period(r):
        return next(i for i in range(1,L+1)
                    if all(pow(r,2*i,t)==1 for t in primes if t!=r))
    H=period(p)
    K=period(q) if q else 1
    count=0
    for h,k in product(range(1,H+1),range(1,K+1)):
        P=p**(2*h+1)
        Q=q**(2*k+1) if q else 1
        U=P*Q*prod(J)
        if case==1:
            a,A,b,B=2*h-2*k,12,-2*h+4*k+4,12
        elif case in (2,3):
            j=J[7]
            a,A,b,B=2*h+4*(j-1),12,-2*h+6*k+4*(2-j),12
        elif case in (4,5):
            a,A,b,B=2*h+2*k+2,4,2*h+4*k+4,8
        elif case==6:
            a,A,b,B=2*k+2,4,2*h+4*k+4,8
        elif case==7:
            a,A,b,B=2*h+2,4,2*h+2*k+3,4
        else:
            a,A,b,B=6*h+6,12,4*h+3,6
        assert L%A==L%B==0
        for alpha,beta in product(range(L),repeat=2):
            M=2**alpha*3**beta*U
            v=(M//P)%p
            if v not in (1,p-1): continue
            sign=1 if v==1 else -1
            if q and (M//Q-sign)%q: continue
            if any((j*M//t-sign)%t for t,j in J.items()): continue
            assert (alpha-a)%A==(beta-b)%B==0
            assert alpha%(6 if case==8 else 2)==0 and beta%2==int(case>=7)
            count+=1
    assert count==counts[case-1]
    print(case,p,q,J,'periods',L,H,K,'accepted',count)
if __name__=='__main__':
    for i,data in enumerate(cases,1): check(i,*data)
