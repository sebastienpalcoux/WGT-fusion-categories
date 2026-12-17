"""Finite prime list and neutral four-row calculation for fam:replace."""
from itertools import combinations
from math import isqrt
from dyadic_caps import triples

def needed(p,h):
    if p<=2*h:
        return 1
    return min((p-1)//u for u in range(1,h+1) if (p-1)%u==0)
def admitted():
    for p in range(5,83):
        if any(p%i==0 for i in range(2,isqrt(p)+1)):continue
        if needed(p,9)<=9 or needed(p,18)<=3:
            yield p
def verify():
    primes=list(admitted())
    assert primes==[5,7,11,13,17,19,23,29,31,37,41,43,73]
    print('Primes',primes)
    inside=[]
    count=0
    for q,r in combinations(primes,2):
        for abc,mod4 in triples((3*q*r)**2):
            count+=1
            if mod4:
                inside.append((q,r,*abc))
    print('Signed triples',count)
    for record in inside:print(*record)
    assert count==18 and len(inside)==6
    print('No surviving neutral four-row calculation.')

if __name__=='__main__':verify()
