from collections import defaultdict,Counter
from itertools import product
from math import gcd
from pairs import centered

def run(q,j,n=60):
    L=16*9*q*gcd(*(p**n-1 for p in (2,3,q)))
    assert L%35==0 and all(pow(p,n+h,L)==p**h for p,h in [(2,4),(3,2),(q,1)])
    D=defaultdict(lambda:defaultdict(list))
    for a,b,c,d in product(range(n+4),range(n+2),(0,1),range(n+1)):
        m=(a>0)+2*(b>0)+4*c+8*(d>0)
        if m.bit_count()<2 or m==15:continue
        F=[2**a,3**b,5**c,q**d]
        val=F[0]*F[1]*F[2]*F[3]
        if 2*val<=7*max(F):continue
        if abs(centered(val,5))>1:continue
        if a<4 and b<2 and d==0 and val<=105:continue
        k=centered(-j*val,7)
        if abs(k)>2:continue
        w=k if j==1 else (1 if k>0 else -1)
        x=val*w%L
        D[(m,abs(k))][x].append((a,b,c,d,w,k,centered(-val,5)))
    keys=sorted(D)
    assert sum(map(len,D.values()))==(51531 if j==1 else 52201)
    rows=set()
    tries=0
    for A,B,C in product(keys,repeat=3):
        if not(A<=B<=C):continue
        if sorted([A[1],B[1],C[1]])!=([1,1,2] if j==1 else [1,2,2]):continue
        a,b,c=A[0],B[0],C[0]
        if a&b&c or not(a&b and b&c and a&c):continue
        if j==2 and sum(not(k&4) for k in [a,b,c])!=1:continue
        U,V,W=sorted((D[A],D[B],D[C]),key=len)
        tries+=len(U)*len(V)
        for x,t1 in U.items():
            for y,t2 in V.items():
                z=(1-x-y)%L
                if z not in W:continue
                if min(gcd(x,y,L),gcd(y,z,L),gcd(x,z,L))<4:continue
                for r in product(t1,t2,W[z]):
                    if sum(k*f*(2 if j==2 and abs(k)==1 else 1) for *_,k,f in r)!=-j:continue
                    rows.add(tuple(sorted(r)))
    return rows

def lift(q,j,n,rows):
    B=3 if n==180 else 6
    L=16*3**B*q*gcd(*(p**n-1 for p in (2,3,q)))
    assert L%35==0 and all(pow(p,n+h,L)==p**h for p,h in ((2,4),(3,B),(q,1)))
    step,b0=(60,2) if n==180 else (180,3)
    def opts(v):
        a,b,c,d,w,k,g=v
        for i in ([a] if a<4 else range(a,n+4,step)):
            for u in ([b] if b<b0 else range(b,n+B,step)):
                for z in ([d] if d<1 else range(d,n+1,step)):
                    yield (w*pow(2,i,L)*pow(3,u,L)*5**c*pow(q,z,L)%L,(i,u,c,z,w,k,g))
    res=set()
    for t in rows:
        D=defaultdict(list)
        x,y,z=sorted(t,key=lambda r:sum(r[h]>0 for h in [0,1,3]))
        for a,b in product(opts(x),opts(y)):
            D[(1-a[0]-b[0])%L].append((a[1],b[1]))
        for c,r in opts(z):
            for a,b in D.get(c,()):
                res.add(tuple(sorted((a,b,r))))
    return res

def verify():
    for j in (1,2):
        T=run(11,j)
        U=lift(11,j,180,T)
        V=lift(11,j,4860,U)
        assert (len(T),len(U),len(V))==((25,0,0) if j==1 else (48,10,8))
        for row in V:
            assert any(d==0 and a<4 and b<6 and 2**a*3**b*5**c in (45,120,1215,2430)
                       for a,b,c,d,*_ in row)
        print("Seven-packet index",j,"triples and lifts",len(T),len(U),len(V))
if __name__=='__main__':
    verify()
