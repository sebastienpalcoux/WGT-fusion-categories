"""Exact checks for the Weil representations.
Python 3.11 or newer with assertions enabled and SymPy installed.
These check scalar and matrix identities, not the categorical arguments.
"""
import sympy as S
from math import comb, prod

def zero(x):
    assert S.cancel(x) == 0, x

# Use a free parameter x and d=2/(x^2-1) to avoid square roots.
x = S.Symbol("x")
d, t = 2/(x*x-1), x-1/x
L, N, M = d*(d-1)*(d-2)/6, d*(d-1)*(d+4)/6, d*(d*d-4)/3
zero(L+N-M-d)
u, v, w = S.eye(3).columnspace()
rows = S.Matrix([[d,1,0],[1,d,0],[0,0,d-1/d]])
bu, bv, bw = (rows[i,:] for i in range(3))
A = S.Matrix([[0,0,-1/d],[0,0,1],[0,1,t]])
for s in (1,-1):
    B = S.Matrix([[0,0,s],[0,0,-s/d],[s,0,t]])
    tr = (A*B).trace()
    zero(tr - t**2+2*s/d)
    tau = S.cancel(-(d*tr+L*x*x+N/x**2)/M)
    k = 1+tau
    beta = (1/d-s*t**2+s*k)/(d-s)
    zero(k-(1/(d*(d+2)) if s==1 else (d-14)/(d*(d-2)*(d+2))))
    zero(beta-(1/(d*(d+2)) if s==1 else 1/(d*(d-2))))
    for a in A*B*A-B*A*B-k*(A-B)+t/d*(u*bu-v*bv)-beta*(u*bw+w*bu-s*(v*bw+w*bv)):
        zero(a)
print("The two signed rotation identities hold.")

z = S.Symbol("z")
def poly(m):
    return sum((-z)**j * S.Rational(prod(1-(-2)**i for i in range(m-j+1,m+1)),
                                    prod(1-(-2)**i for i in range(1,j+1))) for j in range(m+1))
for r, expected in enumerate(([1,-1,1], [1,-1,3,-1,1], [1,-1,11,-5,11,-1,1]),1):
    a = sum(comb(2*r,i)*comb(2*r-i,j)*poly(i)*poly(j)*poly(2*r-i-j)
            for i in range(2*r+1) for j in range(2*r-i+1))
    zero(a/3**(2*r)-sum(v*z**i for i,v in enumerate(expected)))
print("All three unitary moment polynomials agree.")

