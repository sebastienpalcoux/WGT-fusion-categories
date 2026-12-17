"""Integer checks for the exact cube beyond the 216000-square exclusion."""
from math import isqrt


def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))


def orbit(p,L):
    return (p-1)//max(d for d in range(1,L+1) if (p-1)%d==0)


def residue(b,m):
    return min(b%m,-b%m)


def inv(b,m):
    return residue(pow(b,-1,m),m)


def verify():
    candidates=[]
    for p in range(197,548):
        if not prime(p):
            continue
        m3=orbit(p,21)
        m5=orbit(p,12)
        if m3>26 or m5*inv(p,125)**2>75**2:
            continue
        candidates.append(p)
    print('After the 5-isolation and ternary orbit bounds',candidates)
    print('p  m21  m10  m12  c125(p)  c27(p)  c27(2p)')
    for p in candidates:
        print(p,orbit(p,21),orbit(p,10),orbit(p,12),inv(p,125),inv(p,27),inv(2*p,27))
    squares=[]
    for p in candidates:
        for m in range(1,27):
            if (p-1)%m or p-1>10*m:
                continue
            assert m+orbit(p,10)>26 and m>=21
            assert residue(4000*m,p)>isqrt(36-m)
            assert residue(8000*m,p)>isqrt(36-m)
            squares.append((p,m,residue(4000*m,p),residue(8000*m,p)))
    print('Degree 288 present: p,m,abs(4000m),abs(8000m)',squares)
    both=[]
    for p in candidates:
        for a,D,L in ((1,8000,21),(2,4000,10)):
            m=orbit(p,L)
            if m<=26 and m*inv(a*p,27)**2<=18**2:
                both.append((p,D))
    print('Both isolated: p and three-free degree',both)
    assert both==[(229,8000),(271,8000)]
    left=[]
    for p,D in both:
        for k in (1,4,5):
            A=residue(k*pow(D,-1,p),p)
            if A<=36-k*k:
                left.append((p,k,A))
    print('Remaining p, absolute vacuum coefficient and absolute sum',left)
    assert left==[(229,4,15)]
    p=229
    ms=[m for m in range(1,21)if not (p-1)%m and p-1<=21*m]
    print('Orbit lengths through 20',ms)
    assert ms==[12,19]


if __name__=='__main__':
    verify()
