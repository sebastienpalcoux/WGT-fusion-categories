"""Lift the signed records on a five-packet, a q-packet and arbitrary seven."""
from fusion717 import candidates, moments
from itertools import combinations, combinations_with_replacement
from math import lcm
from math import gcd,prod
from itertools import product
from functools import cache
p=(2,3,7)
def vp(d,p):
 x=0
 while d%p==0:
  x+=1;d//=p
 return x
@cache
def mod(n):
 """Extend the common modulus by the largest admissible prime powers."""
 Q=[(u**n-1) for u in p]
 L=gcd(*Q);ex=[]
 for j,u in enumerate(p):
    a=min(vp(Q[i],u) for i in range(3) if i!=j)
    L*=u**a;ex.append(a)
 return L,ex
def value(t,m):
 return prod(pow(u,k,m)for u,k in zip(p,t))*t[3]%m
def ext(x,n,m):
 assert m%n==0
 N,S=mod(n);M,T=mod(m)
 assert M%N==0 and m%n==0
 ranges=[[k] if k<lo else range(k,m+hi,n) for lo,hi,k in zip(S,T,x)]
 out=[(*r,x[3]) for r in product(*ranges)]
 assert all(value(t,N)==value(x,N) for t in out)
 return out
def lift(T,n,m,four):
 M,_=mod(m)
 res=set()
 for U in T:
    options=[ext(x,n,m) for x in U]
    if four:
       DS=[]
       for i in range(3):
          data={}
          for x,y in product(*options[2*i:2*i+2]):
             key=(value(x,M)-value(y,M))%M
             data.setdefault(key,[]).append((x,y))
          DS.append(data)
       for k in set.intersection(*(set(d)for d in DS)):
          for R in product(*(d[k] for d in DS)):
             if (1+sum(value(x,M) for x,y in R)-2*k)%M==0:
                 res.add(sum(R,()))
    else:
       for R in product(*options):
          if (1+sum(value(x,M) for x in R))%M==0:res.add(R)
 return res

from collections import defaultdict
def cen(a,m):
 return (a+m//2)%m-m//2
def terms(q,n,target=None):
 M,S=mod(n)
 assert M%210==0 and M%q==0
 for x,h in zip(p,S):assert pow(x,n+h,M)==pow(x,h,M)
 U,V,W=[[(pow(b,i,M),b**i) for i in range(n+max(t,3))] for b,t in zip(p,S)]
 odd=set()
 wanted=list(combinations((3,7,5,q),3))
 even={a:defaultdict(set) for a in wanted}
 O={a:defaultdict(set) for a in wanted}
 C=5*q
 count=0;pool=defaultdict(set)
 for v,(y,yr) in enumerate(V):
    for w,(z,zr) in enumerate(W):
       for c in (1,5,q,C):
          if v and w and c==C:continue
          r=y*z*c%M
          d=yr*zr*c
          t=max(yr,zr,5 if c%5==0 else 1,q if c%q==0 else 1)
          if c%5 and 2*d<=5 or c%q and 2*d<=q:continue
          for u,(x,xr) in enumerate(U):
             h=x*r%M
             if abs(cen(h,5))>1 or M%q==0 and cen(h,q)**2>q-3:continue
             if (c%5 and 2*d*xr<=5*t) or (c%q and 2*d*xr<=q*t):continue
             count+=1
             if target is not None:
                if h in target:pool[h].add((u,v,w,c))
                if -h%M in target:pool[-h%M].add((u,v,w,-c))
                continue
             if not u:odd.add(h);odd.add((-h)%M)
             for a in wanted:
                l=prod(a)
                missing=l//gcd(l,h)
                if missing not in a:continue
                locations=(even if u else O)[a][missing]
                if h%missing==1:locations.add((-h)%M)
                elif h%missing==missing-1:locations.add(h)
 if target is not None:return pool
 print('terms',q,n,count,len(odd),[(a,[(len(O[a][l]),len(even[a][l])) for l in a]) for a in O])
 return O,even,odd
def signed(q,n):
 M,S=mod(n)
 O,E,D=terms(q,n)
 out=set()
 for P in O:
    A,B,C=sorted(P,key=lambda l:len(O[P][l])*len(E[P][l])+25*prod(len(O[P][d]) for d in P if d!=l))
    options=[v for v in P if v!=A];B,C=sorted(options,key=lambda l:len(O[P][l]))
    before=len(out)
    table=defaultdict(list)
    for y,z in product(O[P][B],O[P][C]):table[(y+z)%M].append((y,z))
    for x,u in product(O[P][A],E[P][A]):
       T=(x-u)%M
       for y,z in table.get((x-1-2*u)%M,()):
          v=(y-T)%M
          if v not in E[P][B]:continue
          if (z-T)%M not in E[P][C]:continue
          h=tuple(sorted([(x,u),(y,v),(z,(z-T)%M)]))
          out.add(sum(h,()))
    print('t4',P,len(out)-before)
 U=[x for x in D if x%3]
 V=[x for x in D if x%7]
 triples=set()
 for x in U:
    for y in V if x%7==0 else D:
       z=(-1-x-y)%M
       if z not in D:continue
       if M%q==0 and any(gcd(a,b,3*7*5*q)==1 for a,b in combinations((x,y,z),2)):continue
       if any(sum(cen(d,t)**2 for d in (x,y,z))>t-1 for t in ((5,q) if M%q==0 else (5,))):continue
       triples.add(tuple(sorted((x,y,z))))
 print('initial',len(out),len(triples));return out,triples


def records(q):
    M,S=mod(60)
    F,H=signed(q,60)
    assert len(F)==3 and len(H)==(5 if q==11 else 6)
    X=[tuple(cen(x,M) for x in row) for row in sorted(F)+sorted(H)]
    grid=terms(q,60,{v%M for row in X for v in row})
    for residue,V in list(grid.items()):
        grid[residue]={tuple((u if u<h else h+(u-h)%60) for u,h in zip(t,S))+(t[3],) for t in V}
    for i,row in enumerate(X):
        R=set(product(*(grid[v%M] for v in row)))
        n=60
        counts=[len(R)]
        for m in (120,360,1080,7560,22680,158760):
            R=lift(R,n,m,len(row)==6)
            n=m
            counts.append(len(R))
        print('lifts',q,row,counts)
        if not R:continue
        A,=R
        T=mod(n)[1]
        assert T==[5,5,3]
        assert tuple(t[3]*prod(b**a for a,b in zip(t,p)) for t in A)==row
        unknown=[h for h,t in enumerate(A) if any(b>=s for b,s in zip(t,T))]
        assert not unknown or (q==11 and row[0]==99 and unknown==[4])
        if len(row)==6:
            assert len({a-b for a,b in zip(row[::2],row[1::2])})==1
            assert 2*(row[0]-row[1])==1+sum(row[::2])
        else:
            assert 1+sum(row)==0
        yield row

def moments_test(q,row):
    if len(row)==6:
        T=min(((row[2*i],row[(2*i+3)%6],row[(2*i+5)%6]) for i in range(3)),
              key=lambda t:prod(gcd(u,v)-1 for u,v in combinations(t,2)))
    else:
        T=row
    H=lcm(*row,8,9,5,7,q)*(1 if len(row)==6 else 2)
    n0=n1=n2=0
    survivors=set()
    for Q in candidates(T):
        n0+=1
        if any(v<0 or v%H for v in moments(T,Q,2)):continue
        n1+=1
        assert len(row)==3
        if any(v<0 or v%H for v in moments(T,Q,3)):continue
        n2+=1
        h=gcd(*(v for k in (2,3) for v in moments(T,Q,k)))
        assert h>0 and h%H==0
        extra=h//H;options=[1]
        for z in p:
            V=[]
            e=1
            while extra%e==0:
                V.append(e)
                e*=z
            options=[r*t for r,t in product(options,V)]
        for r in options:
            M=r*(H//2)
            for j in range(1,3 if q==11 else 5):
                for sign in (-1,1):
                    if (M//5-sign)%5==0 and (j*(M//q)-sign)%q==0:
                        survivors.add((M,j,sign))
    print('moments',q,T,H,n0,n1,n2,sorted(survivors))
    return survivors

def proper_five(M,q,y):
    """Signed contribution y on the sole odd label in H_5."""
    V=[]
    for d in range(2,M//8+1,2):
        if M%d or 2*gcd(d,y)<=5 or d%5 not in (1,4):continue
        dmax=max(z**vp(d,z) for z in (*p,q))
        if 2*d<=(q if d%q else 5)*dmax:continue
        V.append(d if d%5==4 else -d)
    hits=[]
    for A in combinations_with_replacement(V,3):
        if sum(A)!=1-y:continue
        Z=(*A,y)
        assert len(set(map(abs,Z)))==4
        D=min(map(abs,Z))
        assert D*D<M
        choices=[range(D-5*(D//g),-D,-5*(D//g)) for z in Z for g in [gcd(z,D)]]
        good=[Q for Q in product(*choices) if all(sum(v**t*w for v,w in zip(Q,Z))==D**t for t in (1,2))]
        assert not good
        hits.append(Z)
    print('proper five',M,q,y,len(V),hits)
    return hits

def verify():
    A,B=(539,945,-1485),(539,-441,-99)
    C,D=(195,-105,-91),(455,-351,-105)
    result={row:S for q in (11,13) for row in records(q) if (S:=moments_test(q,row))}
    assert result=={A:{(582120,1,-1)},B:{(582120,1,-1)},
                    C:{(98280,2,1),(262080,4,1),(2358720,1,-1)},
                    D:{(98280,2,1)}}
    assert 1-(539-441+99)==-196 and gcd(196,99)==1
    assert all(98280%v for v in (1+2*91+351,1+91+2*351))
    assert proper_five(582120,11,539)==[(44,594,-1176,539)]
    for M in (98280,262080):
        assert not proper_five(M,13,-91)
    assert not proper_five(98280,13,-351)
    assert proper_five(2358720,13,-91)==[(224,624,-756,-91)]
    print('No surviving signed list.')

if __name__=='__main__':verify()
