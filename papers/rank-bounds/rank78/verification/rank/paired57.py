from itertools import product
from pairedcrt import candidates

def verify():
    totals=[]
    for p,q in ((5,7),(7,5)):
        n=0
        for a,b,s in product(range(2,31),range(2,21),(-1,1)):
            U=2**a*3**b
            for P,Q,c in candidates(U,p,q,s):
                n+=1
                assert (c*U*Q-s)%P or (U*P-s)%Q
        totals.append(n)
    assert totals==[2928,1391]
    print("Sparse five and seven lifts",totals)
    for p,q,j,S in ((11,13,1,{3,9}),(11,13,2,{1,7}),(13,11,1,{3}),(13,11,2,{7})):
        assert {i%12 for i,b,a,s in product(range(60),range(60),range(2,32),(-1,1))
                if (2**i*3**b*35*q-s)%p==0 and
                all((2**i*3**b*(35*q//r)*p**(2*a-1)*(j if r==7 else 1)-s)%r==0
                    for r in (5,7,q))}==S

if __name__=='__main__':verify()
