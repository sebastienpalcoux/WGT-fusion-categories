"""Run the finite tests in Proposition fam:project."""
from itertools import product
from math import gcd
from projection import stats
from odd_square import primes_upto
print('N / proper lists / coarse intersections / ordinary / positive')
for N in (144,216,392,*(4*q**12 for q in primes_upto(31) if q!=2)):
    counts=stats(N)
    print(N,*counts,flush=True)
    assert counts[-2:]==(0,0)
# Last profile at N=432. The test also runs with p and t exchanged.
survivors=[]
counts=stats(432,survivors)
print(432,*counts,flush=True)
assert counts==(820,76,1,1)
terms=((216,-1,-1,1),(56,-1,-1,1),(84,1,1,1),(189,1,1,1))
assert survivors==[(pos,(7,5,1,terms)) for pos in (False,True)]
T=[d*h for d,h,k,m in terms]
assert all(sum(u*v for u,v in zip(I,T))%49!=1
           for I in product((0,1),repeat=4) if min(I)==0)
assert 2*gcd(216,56)<35 and 2*216//27<35
print('Only p=5, t=7 and signed terms',T)
print('At t=7, the intersection modulo 49 and mixing force exponent two.')
print('Swapping p and t leaves no profile at p=7.')
