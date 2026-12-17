"""Simultaneous bounds for the low-multiplicity single-sparse rows."""
from itertools import product
from math import prod,lcm
import lowcost78

def exclusion(x):
    if x.m==3 and lowcost78.rule(x):
        return 'jointlow78'

def split(x):
    if not lowcost78.rule(x) or x.m==3:return
    a,b=((118,20) if 7 in x.sparse else (120,82) if not x.m else (120,120))
    h=x.start
    return ((*x.row[:h],max(a,x.low[0]),max(b,x.low[1]),*x.row[h+2:]),)

def verify():
    for p,J,A,n,U,V,count,odd in (
           (7,(5,13),2,9,118,20,12,0),
           (13,(5,7),1,7,120,82,6,0),
           (13,(5,7,11),1,7,120,120,150,1)):
        K=prod(J)
        N=lcm(p-1,*(q-1 for q in J))
        valid=[]
        for a,b,g,e,t in product(range(N),range(N),range(1,N,2),(1,-1),range(1,A+1)):
            z=(2**a)*(3**b)*K
            if (z*t-e)%p or any((z*p**g//q-e)%q for q in J):continue
            valid.append((a,b,g,e,t))
            assert a%2==b%2==odd
        assert len(valid)==count
        assert (3**119*K*p**(n-2))**3 < 2**800
        for a,b,g,e,t in valid:
            for h in range(3,n,2):
                if h%N!=g:continue
                for i in range(a,800,N):
                    for j in range(b,800,N):
                        if i<2 or j<2 or (i>=U and j>=V):continue
                        z=2**i*3**j*K
                        R=(e*pow(z,-1,p**h))%(p**h)
                        if R not in ({1}|{1+p**l for l in range(0,h-2,2)} if A==2 else {1}):continue
                        assert (z*p**h//(5*max(2**i,3**j)))**3<=125*max(2**i,3**j)
        print('Sparse',p,'packets',J,'period',N,'count',len(valid),'parity',odd,'minima',U,V)
    assert (8*91*5**7)**5<3**182
    print('Three fours excluded.')

if __name__=='__main__': verify()
