"""Cyclic test for the ternary neutral matrix on fixed orbits."""
from functools import lru_cache
from math import isqrt
from collections import Counter
from both import psd

@lru_cache(None)
def cyclic(n):
    # Least squared cost of a feasible cyclic row, by total.
    assert 1<=n<=12
    result={}
    row=[0]*n
    m=n//2+1
    def rec(i,b,t):
        if i==m:
            if abs(t)>6:return
            if b>=result.get(t,36):return
            if all(psd([[6*(h==j)+sign*row[h-j] for j in range(n)]for h in range(n)]) for sign in (-1,1)):
                result[t]=b
            return
        u=1 if (2*i)%n==0 else 2
        for z in (1,-2,4,-5):
            cost=b+u*z*z
            if cost>=36:continue
            row[i]=row[-i]=z
            rec(i+1,cost,t+u*z)
    rec(0,0,0)
    return result

if __name__=='__main__':
    for n in range(1,13):
        print(n,sorted(cyclic(n).items()))
    assert 0 not in cyclic(12)

