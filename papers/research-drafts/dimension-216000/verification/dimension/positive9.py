"""Dyadic valuation nine. All repeated positions are listed individually."""
from collections import Counter,defaultdict
from itertools import product, combinations_with_replacement as comb

def mul(x,y):return sum(a*b for a,b in zip(x,y))
def sq(x):return mul(x,x)
def ps(a,b,d):return min(a,d)>=0 and a*d>=b*b
def split(K,U):
    Z=defaultdict(list)
    for rows in product(*(list(comb([-1,1],r)) for r in Counter(zip(K,U)).values())):
        D=sum(rows,())
        Z[mul(D,K)].append(D)
    return Z
def parts(f,s):
    n=f+6
    l=f if s>0 else n
    for h in range(min(l,1)+1):
        K=(1,)*(l-h)+(3,)*h
        M=sq(K)
        if M+int(s>0)>16:continue
        for U1 in comb((-3,-1,1,3,5),l-h):
            for U2 in comb((1,3,5),h):
                U=U1+U2
                W=sq(U)
                H=mul(K,U)
                if W>16*(f+1) or sum((5-abs(u))**2 for u in U)>16*n:continue
                if s<0 and ((W-16*(f+1))%25 or (H-16)%5
                       or not ps(16-M,16-H,16*(f+1)-W)):continue
                for S,ds in split(K,U).items():
                    if s<0 and S%3:continue
                    for J in (range(-15,16,2) if s>0 else (0,)):
                        z=J+4*S
                        if s>0:
                            a=256-J*J-16*M
                            b=256-J*z-16*H
                            d=256*(f+1)-z*z-16*W
                            if b%5 or d%25 or not ps(a,b,d):continue
                        r0=4*z%5
                        for D in ds:
                            A=Counter()
                            B=Counter()
                            for k,u,t in zip(K,U,D):
                                r=u*t%5
                                if k==3 or (s>0 and r==r0):continue
                                A[r]+=t
                                if abs(u-k)<=2:B[r,t]+=1
                            if all(a%3==0 and abs(a)<=3*B[r,1 if a>0 else -1]
                                   for r,a in A.items()):
                                yield r0,J,S,K,U,D
def contacts(U,D,r0):
    Z={(x*t,x*u) for t,u in zip(D,U) for x in (-1,1)}
    Z.add((0,0))
    return {(k,k+2*(a+c),(k*r0+2*(b+d))%5)
        for k in (1,3) for a,b in Z for c,d in Z if k==1 or (c,d)==(0,0)}

def count(f):
    q=16*(f+6)
    g=[0]*3
    lists=defaultdict(list)
    for r,_,T,L,V,E in parts(f,-1):
        lists[r].append((T,L,V,E))
    for r,J,S,K,U,D in parts(f,1):
        H=contacts(U,D,r)
        for T,L,V,E in lists[r]:
            if not all((k,u,t%5) in H for k,u,t in zip(K+L,U+V,D+E)):continue
            g[0]+=1
            m=sum((5-abs(u))**2 for u in V)
            for W in product(*(tuple(w for w in range(-8,9,2) if (w-u)%5==0) for u in U)):
                v=T*T+sq(W)
                if v>q or (v-q)%25 or mul(D,W)!=mul(E,V)-T:continue
                g[1]+=1
                if v==q and m>q-100 and T%8:continue
                g[2]+=1
    return g
if __name__=="__main__":
    for f in range(11):print(f,count(f),flush=True)
