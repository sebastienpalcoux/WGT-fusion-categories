from math import gcd
from itertools import product
from pairs import centered

def verify():
 n=36
 L=16*27*gcd(2**n-1,3**n-1)
 assert L==10087262640 and pow(2,40,L)==16 and pow(3,39,L)==27
 T=[]
 for a,b,c in product(range(40),range(39),[5,65]):
    d=2**a*3**b*c
    j=centered(-d,7)
    t=centered(-d,13)
    if abs(j)!=1 or abs(t)>3:continue
    if gcd(d,2106)<4:continue
    if t and 2*d<=13*max(2**a,3**b,5):continue
    if 2*d<=7*max(2**a,3**b,5,13 if c==65 else 1):continue
    T.append((a,b,c,j,t,(j*d)%L))

 by={}
 for x in T:by.setdefault(x[5],[]).append(x)
 R=[x for x in T if x[0]%12==11]
 O=[x for x in T if x[0]==0 and x[2]==65]
 rows=[]
 for x,y,z in product(R,O,T):
    for w in by.get((-2105-2*x[5]-y[5]-z[5])%L,()):
        if z>w:continue
        r=x,x,y,z,w
        if not any(a[1]==0 and a[2]==65 for a in r):continue
        if sum(a[3]*a[4] for a in r)!=-1 or sum(a[4]**2 for a in r)>11:continue
        rows.append(r)
 assert (len(T),len(R),len(O),len(rows))==(780,39,13,0)
 print("Six-companions at seven, packet thirteen   extensions 0")
if __name__=='__main__':verify()
