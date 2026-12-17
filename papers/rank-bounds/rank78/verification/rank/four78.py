"""Four simultaneous index-one packets on {2,3,5,7,11,13}."""
from itertools import product
from math import gcd
from qmom77 import d,k,lift,modulus
from fourrepeat74 import EXPECTED,CRT
from fourjoint import L
from pairs import exponent_pairs

def verify():
    P=5005
    A=((8,0,1001),(0,6,1001),(12,6,1),(7,3,1001))
    residues={x for row in EXPECTED for x in row}
    V={}
    for (a,b),c in product(exponent_pairs(60),[u for u in range(1,1002) if 1001%u==0]):
        x=2**a*3**b*c%L
        if x in residues:
            assert x not in V
            V[x]=(a,b,c)
    assert all(924 in Q for Q in EXPECTED[:-1]) and V[924]==(2,1,77)
    assert 924**4 < 2**15*3**9*P
    assert tuple(V[x] for x in EXPECTED[-1])==A
    R={A};m=60;counts=[]
    for n in (180,360,720,1440,2880,5760):
        R=lift(R,m,n,m==60)
        counts.append(len(R));m=n
    assert counts==[1,1,1,4,4,1] and R=={tuple(sorted(A))}
    Z,a0,b0=modulus(n)
    assert (a0,b0)==(9,3) and d(A[0])==256256
    assert 256256**4<2**72<3**72
    pairs=[(a,b) for a in range(15,72) for b in range(9,72)
           if (a%60,b%60) in CRT and 2**a*3**b*P<256256**4]
    assert pairs==[(15,21)]
    M=2**15*3**21*P
    print('Four packet lifts',counts,'exponents',pairs)
    C=[d(t)*k(t,5) for t in A];D=d(A[2])
    assert C==[-256256,729729,2985984,-3459456] and sum(C)==1
    for s in (2**15,3**21):
        assert [h for h in range(16) if (sum(c for i,c in enumerate(C) if h>>i&1)-1)%s==0]==[15]
    def pool(y):
        step=6*(P if y==D else 5)*(D//gcd(D,y))
        return range(D-step,-D,-step)
    U=[pool(abs(c)) for c in C]
    assert list(map(len,U))==[17,48,198,230]
    assert D**2<M<D**3
    counts=[0,0,0]
    for x,y,w in product(U[0],U[1],U[3]):
        num=D-C[0]*x-C[1]*y-C[3]*w
        if num%D or num//D not in U[2]:continue
        z=num//D
        counts[0]+=1
        if D**2!=C[0]*x*x+C[1]*y*y+C[2]*z*z+C[3]*w*w:continue
        counts[1]+=1
        h=D**3-C[0]*x**3-C[1]*y**3-C[2]*z**3-C[3]*w**3
        if h>=0 and h%(5*M)==0:counts[2]+=1
    assert counts==[160072,16,0]
    print('Four packet character choices',list(map(len,U)),'survivors',counts)

if __name__=='__main__':verify()
