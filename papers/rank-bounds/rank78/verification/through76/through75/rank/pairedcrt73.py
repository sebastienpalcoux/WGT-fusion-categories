from itertools import product
from pairedcrt import odd_powers,divisors

def candidates(U,s):
    for P in odd_powers(5,4*U):
        for Q in divisors(11,U*P-s):
            if P<Q:yield P,Q,3
    for Q in odd_powers(11,4*U):
        for P in divisors(5,3*U*Q-s):
            if Q<P:yield P,Q,3
    for L in odd_powers(5,4*U):
        for P in odd_powers(5,(3*U+1)*L,L*25):
            for Q in divisors(11,U*P-s):
                if P<Q:yield P,Q,2+P//L
        for Q in odd_powers(11,(3*U+1)*L):
            if Q>L:
                for H in divisors(5,2*U*Q-s,25):
                    if L*H>Q:yield L*H,Q,2+H
    for Q in odd_powers(11,4*U):
        for H in divisors(5,2*U*Q-s,25):
            for L in odd_powers(5,(3*U+1)*Q):
                if L>Q:yield L*H,Q,2+H

def verify():
    count=0
    for a,b,s in product(range(3,31),range(2,20),(-1,1)):
        U=7*2**a*3**b
        for P,Q,c in candidates(U,s):
            count+=1
            assert (c*U*Q-s)%P or (U*P-s)%Q, (a,b,s,P,Q,c)
    assert count==2425
    print("Extra sparse lifts at eleven",count)
if __name__=="__main__":verify()
