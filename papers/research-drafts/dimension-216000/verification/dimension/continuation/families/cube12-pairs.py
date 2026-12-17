"""Exact arithmetic for the two neutral orbit inequalities."""
from math import isqrt

def inertia(p, bound):
    return (p-1) // max(i for i in range(1,bound+1) if (p-1) % i == 0)

def inverse(p, modulus):
    x=pow(p,-1,modulus)
    return min(x,modulus-x)

print("p m3 m5 k5 m5*k5^2 k3 m3*k3^2")
for p in range(67,262):
    if any(p%i==0 for i in range(2,isqrt(p)+1)):
        continue
    m3=inertia(p,10)
    m5=inertia(p,6)
    k5=inverse(p,125)
    if m3>26 or m5*k5**2>75**2:
        continue
    k3=inverse(p,27)
    print(p,m3,m5,k5,m5*k5**2,k3,m3*k3**2)
    assert (p-1)%5 or p-1>5*26
    assert m3*k3**2>18**2
