"""No odd signed triple on 235713 with single activity at seven and thirteen."""
from itertools import product
from math import gcd, prod


def modulus(n):
    bases = (3,7,13)
    def val(x,p):
        h = 0
        while x%p==0:
            x //= p
            h += 1
        return h
    h = {p:min(val(q**n-1,p) for q in bases if q!=p) for p in bases}
    L = prod(p**h[p] for p in bases)*gcd(*(p**n-1 for p in bases))
    assert all(h[p]>0 and pow(p,n+h[p],L)==pow(p,h[p],L) for p in bases)
    return L,h


def stage(n=12, old=None, rows=None):
    L,h = modulus(n)
    if old is None:
        C = (-5,-1,1,5)
        rows = ((None,None,None,None,c,d,e,i,j)
                for c,d,e in product(C,repeat=3)
                for i in (1,0) if not i or abs(c)==5
                for j in (1,0) if not j or abs(e)==5)
        def options(p,r):
            return range(2 if p==3 else 1,n+h[p])
    else:
        M,g = modulus(old)
        assert L%M==n%old==0 and all(h[p]>=g[p] for p in g)
        def options(p,r):
            return (r,) if r<g[p] else range(r,n+h[p],old)
    terms = []
    for a0,b0,u0,v0,c,d,e,i,j in rows:
        for a,b in product(options(7,a0),options(13,b0)):
            P = pow(7,2*a+1,L)
            Q = pow(13,2*b+1,L)
            R = pow(7,a,L)
            x = c*(R if i else P)*Q
            if x%3!=2: continue
            for u in options(3,u0):
                y = d*Q*pow(3,u,L)
                if y%7!=6: continue
                for v in options(3,v0):
                    z = e*(R if j else P)*pow(3,v,L)
                    if (1+x+y+z)%L==0:
                        terms.append((a,b,u,v,c,d,e,i,j))
    return terms


def verify():
    rows = None
    old = None
    counts = []
    for n in (12,60,180):
        rows = stage(n, old, rows)
        counts.append(len(rows))
        old = n
    print("Signed odd triples with single seven and thirteen", counts)
    assert counts == [162,4,0] and not rows

if __name__=='__main__':
    verify()
