"""A six-companion at seven with complete packets at 5, 7 and 17."""
from math import gcd
from itertools import product,combinations,combinations_with_replacement
from pairs import centered,exponent_pairs
from more import period

from higher import ordinary,k
from collections import defaultdict

def verify():
 q,r=17,48
 L=period(r)
 J=(5,7,q)

 def eligible(a,b,c):
     factors = (2**a,3**b,gcd(c,5),gcd(c,7),gcd(c,q))
     if sum(t>1 for t in factors) < 2:
         return False
     d = 2**a*3**b*c
     for p in J:
         if d%p and (2*d <= p*max(factors) or
                     abs(k(d,p)) > (1 if p<10 else 3 if q==17 else 4)):
             return False
     return True

 def meets(u,v):
     z = gcd(u,v,L)
     return z>1 and all(2*z>p for p in J if u%p and v%p)

 def budget(X):
     return all(sum(k(d,p)**2 for d in X) <= p-1 for p in J)

 powers = defaultdict(list)
 for (a,b),c in product(exponent_pairs(r),(1,7,q,7*q)):
     if not eligible(a,b,c):
         continue
     d = 2**a*3**b*c % L
     powers[d].append(a)

 n0=0
 HH=set()
 for v in ordinary(q,r):
     if not all(d in powers for d in v):continue
     if not all(meets(x,y) for x,y in combinations(v,2)):continue
     n0+=1
     if len(set(v))==4 and sum(k(d,5) for d in v)!=0:continue
     for u,vv in combinations(v,2):
         if u==vv:assert all(a%4!=1 for a in powers[u])
     assert sum(k(d,17)**2 for d in v)==1
     h,=(d for d in v if d%7)
     HH.add(h)
 assert n0==9 and HH=={204,2176,7344,82944}
 for a,b,e in product(range(48),range(48),(-1,1)):
     if all((2**a*3**b*(595//p)+e)%p==0 for p in J):
         assert b%8==4 and (a!=6 or b==12)
 n=48
 L=period(n)
 T=[]
 for (a,b),c in product(exponent_pairs(n),(5,85)):
    d=2**a*3**b*c
    j=centered(-d,7)
    t=centered(-d,17)
    if abs(j)!=1 or abs(t)>3:continue
    if t and 2*d<=17*max(2**a,3**b,5):continue
    if 2*d<=7*max(2**a,3**b,5,17 if c==85 else 1):continue
    T.append((a,b,c,j,t,(j*d)%L))
 for h in (204,82944,2176,7344):
    base=1-h*centered(-h,7)
    need=-1-centered(-h,7)*centered(-h,17)
    U=[x for x in T if gcd(x[5],h,L)>3]
    R=[x for x in U if x[0]>=5 and x[0]%4==1]
    O=[x for x in U if not x[0]]
    rows=[]
    by=defaultdict(list)
    for x,y in product(R,O):
        by[(base-2*x[5]-y[5])%L].append((x,y))
    for z,w in combinations_with_replacement(U,2):
        for x,y in by.get((z[5]+w[5])%L,()):
            r=x,x,y,z,w
            if sum(a[3]*a[4] for a in r)!=need or sum(a[4]**2 for a in r)>15:continue
            if any(u[4] and v[4] and 2*gcd(u[5],v[5],L)<=119 and gcd(u[5],v[5],L)%16 and gcd(u[5],v[5],L)%27 for u,v in combinations(r,2)):continue
            rows.append(r)
    assert not rows
    print("No seven-companion, last prime 17   h",h,"lists",len(U),len(R),len(O),"survivors",len(rows))
if __name__=='__main__':verify()
