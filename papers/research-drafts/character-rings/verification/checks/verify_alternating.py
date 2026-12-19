"""Resultants and identities for the alternating groups.

Run with Python 3 and SymPy. No group enumeration is involved.
The determinant factors are from Morrison, Peters and Snyder, arXiv:1501.06869v4,
Fact 6.7 and Appendix B. Row j, column i of the coefficient matrix below gives
[d**i t**j] Q_8,12 from the authors' polynomials/Q_8,12.m.
This checks the algebra after the graphical identities, not the identities themselves.
"""
from sympy import symbols, factor, expand, ground_roots, resultant, cancel, I, Matrix

d, t = symbols('d t')
h = d**2 - d - 1
D = d + (d + 1)*t
B = (d + 1)*t**2 - 1
H = (2*D*(1+d*t) + h*B)**2 - B**2 - 4*D*(1+t-t**2)
assert expand(H.subs(t,0) - d*(d-2)*(d**2-4*d-1)) == 0

so = d*(t-1) - t + 2
aba = t**2 - t - 1
g2 = (d**2*t**5 + d*(2*t**5-4*t**4-t**3+6*t**2+4*t+1)
      + t**5-4*t**4+t**3+7*t**2-2)
q23 = (d**2*(t**3+t**2-2*t-1) + d*(2*t**3-2*t**2+t)
       + t**3-3*t**2+t+4)
q45 = (d**4*t**5 + d**3*(3*t**5-3*t**4-3*t**3+7*t**2+5*t+1)
       + d**2*(3*t**5-5*t**4-5*t**3+10*t**2+12*t+2)
       + d*(t**5-t**4-5*t**3+3*t**2+9*t+5) + t**4-3*t**3+4*t+1)
coefficients = [
    [-10,-82,-74,-40,13,5,-1,0,0],
    [-82,-308,-429,-211,77,36,-10,0,0],
    [-90,-173,-341,-11,297,87,-39,0,0],
    [230,861,1679,1904,1030,168,-55,0,0],
    [313,1325,3183,3692,2058,568,80,0,0],
    [-223,-328,78,770,1349,1100,353,-1,0],
    [-251,-1257,-2875,-2892,-759,567,285,-6,0],
    [162,162,-281,-566,-519,-353,-118,1,0],
    [53,531,1491,1702,695,-37,9,52,0],
    [-58,-158,-206,-194,14,298,266,70,0],
    [14,-63,-351,-505,-260,-21,-3,-11,0],
    [-1,34,158,247,125,-56,-76,-17,2],
    [0,-4,-20,-36,-20,20,36,20,4],
]
q812 = sum(c*d**i*t**j for j,row in enumerate(coefficients)
           for i,c in enumerate(row))
for name, f, expected in [
    ('SO(3)',so,[-1,0,1,2]), ('ABA',aba,[0]), ('G2',g2,[-1,0,2,3]),
    ('Q23',q23,[-1,0,2,3]), ('Q45',q45,[-1,0,3]), ('Q812',q812,[-1,0,1,3])
]:
    R = resultant(H,f,t)
    assert R != 0
    roots = sorted(ground_roots(R,d).keys())
    print(name, 'rational roots in d', roots)
    assert roots == expected

delta, b = symbols("delta b")
n = delta**2
qnum = [0,1]
for j in range(2,11):
    qnum.append(expand(delta*qnum[-1] - qnum[-2]))
K = cancel(qnum[10]/qnum[5])
p = qnum[4]*qnum[6]
assert expand(p-(qnum[5]**2-1)) == 0
assert expand(4*p+K**2-n*qnum[5]**2) == 0
for s in [1,I]:
    W = K**2 - 2 - 2*s**2
    G = Matrix(10,10,lambda i,j: {0:delta,1:s,9:1/s}.get((j-i)%10,0))
    inv = G.inv(method="DM")
    assert cancel(W*inv[0,0]-qnum[10]) == 0
    for i,j in [(5,0),(0,5)]:
        assert cancel(W*inv[i,j]+(s+1/s)*qnum[5]) == 0
    eq = W-(4+b**2)+4*b*(s+1/s)/K
    rhs = -(b-K)*(b+K-8/K) if s==1 else K**2-4-b**2
    assert cancel(eq-rhs) == 0
print('Cyclic Gram inverse and quadratic equations verified.')
L = n*(n-1)*(n-5)/6
N = (n-1)*(n-2)*(n-3)/6
M = n*(n-2)*(n-4)/3
assert expand(1 + L + N - M)==0
print('Trace identity verified.')
