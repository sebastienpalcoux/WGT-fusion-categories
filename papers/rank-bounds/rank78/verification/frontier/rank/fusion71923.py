"""Six fours with packet primes seven and nineteen or twenty-three."""
from fusion717 import mod,lift,candidates,p
from math import gcd,prod
from itertools import product
from itertools import combinations
from collections import defaultdict
def cen(a,m):
 return (a+m//2)%m-m//2
def terms(q,n,target=None):
 M,S=mod(n)
 assert M%210==0 and (M%q==0)==(q==19)
 for x,h in zip(p,S):assert pow(x,n+h,M)==pow(x,h,M)
 U,V,W=[[(pow(b,i,M),b**i) for i in range(n+max(t,3))] for b,t in zip(p,S)]
 odd=set()
 wanted=list(combinations((3,5,7,q),3))
 even={a:defaultdict(set) for a in wanted}
 O={a:defaultdict(set) for a in wanted}
 C=7*q
 count=0;pool=defaultdict(set)
 for v,(y,yr) in enumerate(V):
    for w,(z,zr) in enumerate(W):
       for c in (1,7,q,C):
          if v and w and c==C:continue
          r=y*z*c%M
          d=yr*zr*c
          t=max(yr,zr,7 if c%7==0 else 1,q if c%q==0 else 1)
          if c%7 and 2*d<=7 or c%q and 2*d<=q:continue
          for u,(x,xr) in enumerate(U):
             h=x*r%M
             if abs(cen(h,7))>2 or M%q==0 and cen(h,q)**2>q-3:continue
             if (c%7 and 2*d*xr<=7*t) or (c%q and 2*d*xr<=q*t):continue
             count+=1
             if target is not None:
                if h in target:pool[h].add((u,v,w,c))
                if -h%M in target:pool[-h%M].add((u,v,w,-c))
                continue
             if not u:odd.add(h);odd.add((-h)%M)
             for a in wanted:
                l=prod(a)
                if q in a and M%q:
                    missing=(l//q)//gcd(l//q,h)*(1 if c%q==0 else q)
                else:
                    missing=l//gcd(l,h)
                if missing not in a:continue
                locations=(even if u else O)[a][missing]
                if missing==q and M%q:
                    locations.update((h,(-h)%M))
                elif h%missing==1:locations.add((-h)%M)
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
 V=[x for x in D if x%5]
 triples=set()
 for x in U:
    for y in V if x%5==0 else D:
       z=(-1-x-y)%M
       if z not in D:continue
       if M%q==0 and any(gcd(a,b,3*5*7*q)==1 for a,b in combinations((x,y,z),2)):continue
       if any(sum(cen(d,t)**2 for d in (x,y,z))>t-1 for t in ((7,q) if M%q==0 else (7,))):continue
       triples.add(tuple(sorted((x,y,z))))
 print('initial',len(out),len(triples));return out,triples

def verify():
 assert signed(19,36)==(set(),set())
 F,H=signed(23,60)
 assert len(F)==1 and len(H)==3
 M,S=mod(60)
 X=[(575,-12880,39375,25920,-13041,-26496),
     (161,1863,-2025),(161,1771744113,-1771744275),(575,1449,-2025)]
 assert {tuple(cen(x,M) for x in row) for row in F|H}==set(X)
 grid=terms(23,60,{v%M for row in X for v in row})
 for residue,terms0 in list(grid.items()):
    grid[residue]={tuple((u if u<h else h+(u-h)%60) for u,h in zip(t,S))+(t[3],) for t in terms0}
 counts=[]
 for i,row in enumerate(X):
    R=set(product(*(grid[v%M] for v in row)))
    n=60
    counts.append([len(R)])
    for m in (120,360,1080,3240,16200):
       R=lift(R,n,m,False,i==0)
       counts[-1].append(len(R));n=m
    if i==2:
        assert not R
        continue
    A,=R
    S=mod(n)[1]
    assert S==[5,5,3]
    assert tuple(t[3]*prod(u**a for u,a in zip(p,t)) for t in A)==row
    unknown=[h for h,t in enumerate(A) if any(b>=s for b,s in zip(t,S))]
    if i==0:
        assert unknown==[2,3,5]
        assert len({u-v for u,v in zip(row[::2],row[1::2])})==1
        assert 1+sum(row[::2])==2*(row[0]-row[1])
    else:
        assert not unknown
 print('23 lifts',counts)
 assert counts==[[1,1,1,1,1,1],[1,1,1,1,1,1],[1,0,0,0,0,0],[1,1,1,1,1,1]]
 assert not list(candidates((575,25920,-26496)))
 assert gcd(161,2025)==1
 assert [cen(d,7) for d in X[-1]]==[1,0,-2]
 assert 3+4>6
 print('No linear table at t=4. No admissible seven-vector at t=8.')

if __name__=='__main__':verify()
