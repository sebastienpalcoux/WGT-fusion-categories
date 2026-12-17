from math import gcd
from itertools import product
from pairs import centered,exponent_pairs
from more import period
def verify():
 n=60
 L=period(n)
 T=[]
 for (a,b),c in product(exponent_pairs(n),[5,55]):
    d=2**a*3**b*c
    j=centered(-d,7)
    t=centered(-2*d,11)
    if abs(j)!=1 or abs(t)>2:continue
    if t and 2*d<=11*max(2**a,3**b,5):continue
    if 2*d<=7*max(2**a,3**b,5,11 if c==55 else 1):continue
    T.append((a,b,c,j,t,(j*d)%L))
 J=[]
 for a,b in exponent_pairs(n):
    d=2**a*3**b*35
    k=centered(-2*d,11)
    if abs(k)<=2:
        J.append((a,b,k,(k//abs(k)*d)%L))
 counts=[]
 for A,B,h in ((61,4,99),(61,4,1056),(10,31,11264),(68,5,11264)):
    base=1-h*centered(-h,7)
    U=[x for x in T if gcd(x[5],h,L)>3]
    by={}
    for x in U:by.setdefault(x[5],[]).append(x)
    R=[x for x in U if x[0]>=4 and (x[0]+1-A)%60==0]
    O=[x for x in U if (x[0] if h%2==0 else x[1])==0]
    rows=[]
    for x,y,z in product(R,O,U):
        for w in by.get((base-2*x[5]-y[5]-z[5])%L,()):
            if z>w:continue
            r=x,x,y,z,w
            if sum(a[3]*a[4] for a in r)!=-2 or sum(a[4]**2 for a in r)>14:continue
            m=[a for a in r if abs(a[4])==1]
            if m and (len(m)!=2 or m[0]!=m[1]):continue
            rows.append(r)
    for u in rows:
        # The intersection with H_11 is a single even degree.
        inter=[t for t in u if t[4]]
        assert len(inter)==1 and inter[0][0]>0
        assert len(set(u))==4
        fixed=[w for w in J if abs(w[2])==2]
        moving=[w for w in J if abs(w[2])==1]
        Uv={w[3]:w for w in fixed}
        goal=1-inter[0][5]//inter[0][3]*inter[0][4]//2
        output=[]
        hp=[2*3**4*7] if A==61 else [2**7*3**2*7,2**13*7]
        for d0 in hp:
            z=(goal-d0*centered(-2*d0,11)//2)%L
            for m in moving:
                if (m[0]+1-A)%60==0 and m[0]>=4:
                    for x in fixed:
                        if x[0]!=0:continue
                        y=Uv.get((z-m[3]-x[3])%L)
                        if y is None:continue
                        output.append((m,x,y))
                if m[0]==0:
                    for x in fixed:
                        if (x[0]+1-A)%60==0 and x[0]>=4 and (z-m[3]-2*x[3])%L==0:
                            output.append((m,x,x))
        assert not output
    counts.append((len(U),len(R),len(O),len(rows)))
 assert len(T)==1905 and counts==[(1896,31,62,9),(1905,31,21,0),
                                   (1897,31,21,0),(1897,29,21,1)]
 print("Companions at both seven and eleven   no extensions from",counts)
if __name__=='__main__':verify()
