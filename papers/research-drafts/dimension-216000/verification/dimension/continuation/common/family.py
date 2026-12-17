"""Two-prime compression. Only the residue of the common degree is used."""
from collections import defaultdict
from itertools import product
from math import gcd,isqrt

def candidates(p,q,n,d,lam):
    # k is the vacuum entry at any common nonunit.
    for k in range(-p*(p+1),p*(p+1)+1):
        if k%q or k==0 or k%p==0 or 4*n*k*k>(p*(p+1))**2:continue
        for a in range(1-p,p*p):
            if (a*d-k)%p:continue
            b=a+lam*k
            if not -p<=b<=p*p:continue
            if (a+p)*(b+p)<n*k*k or (p*p-a)*(p*p-b)<n*k*k:continue
            yield a,k,b

def calc():
    sets=defaultdict(list)
    for d in range(1,35):
        if gcd(d,35)!=1:continue
        for n in (2,3,4):
            for lam in range(-3,4):
                if (d*(n*d-lam)-1)%35 or 49*(lam**2+4*n)>900:continue
                A=list(candidates(5,7,n,d,lam))
                B=list(candidates(7,5,n,d,lam))
                for (a,t,b),(c,k,f) in product(A,B):
                    assert c*t+b*k==a*k+f*t
                    sets[d].append((n,lam,a,t,b,c,k,f,c*t+b*k,n*t*k+b*f))
    return sets

if __name__=='__main__':
    S=calc()
    print('Residues passing both interval tests')
    for d,r in sorted(S.items()):
        print(d, len(r),sorted(set(x[:2] for x in r)))
    print('At d=48, absolute off-diagonal value one')
    r=[x for x in S[48%35] if abs(x[-2])==1]
    print(*r)
    assert r==[(2,-1,9,7,2,3,-10,13,1,-114)]
    assert not S[24]
