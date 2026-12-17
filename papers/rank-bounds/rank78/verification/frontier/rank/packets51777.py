"""Six fours with packet primes seven and seventeen at arbitrary exponent of five."""
from itertools import combinations,product
from math import gcd
from fractions import Fraction as F
from collections import defaultdict
L=16*9*gcd(2**48-1,3**48-1)
def k(x,p):return (x+p//2)%p-p//2
def terms():
 assert pow(2,52,L)==16 and pow(3,50,2*L)==9 and pow(5,97,2*L)==5
 for v,z,g,h in product(range(50),range(98),(1,7),(1,17)):
    if g*h==119 and v and z:continue
    u=3**v;y=5**z
    A=u*y*g*h
    t=max(u,y,g,h)
    if g==1 and 2*A<=7:continue
    if h==1 and 2*A<=17:continue
    for i in range(52):
        d=A<<i
        if g==1 and 2*d<=7*t:continue
        if h==1 and 2*d<=17*t:continue
        if abs(k(d,17))>3 or abs(k(d,7))>2:continue
        for sign in (-1,1):
          yield d*sign,(i,v,z,g*h*sign)
def filterraw():
 B=[set(),set()]
 for d,(i,v,z,c) in terms():B[i>0].add(d%(2*L if not i else L))
 W=set()
 for primes in combinations((3,5,7,17),3):
    D=[[{d for d in M if (d+1)%p==0 and all(d%q==0 for q in primes if q!=p)} for p in primes] for M in B]
    order=sorted(range(3),key=lambda i:len(D[0][i]))
    A,B1,C=[D[0][i] for i in order]
    E,F,G=[D[1][i] for i in order]
    # Probe the shorter of the two possible lists determining z.
    count=0
    for x,y in product(A,B1):
        diff=x-y-1
        if len(C)>len(E):
           options=((diff-2*e)%(2*L) for e in E)
        else: options=C
        for z in options:
            if z not in C:continue
            u=(diff-z)//2
            if u%L in E and (u+y-x)%L in F and (u+z-x)%L in G:
                count+=1
                R=tuple(sorted((v%L,(u+v-x)%L) for v in (x,y,z)))
                W.add(R)
    print('base',primes,count,len(W),flush=True)
 return W

def lift(W,n=288):
 T=gcd(2**n-1,3**n-1,5**n-1)
 L1=32*27*5*T
 assert L1%L==0
 print('lift',n,L1,T,flush=True)
 def per(p):
    h=0
    while pow(p,h+n,L1)!=pow(p,h,L1):h+=1
    return h
 period={p:per(p) for p in [2,3,5]}
 print('offsets',period)
 M={x for R in W for pair in R for x in pair}
 dct=defaultdict(set);ops=0
 for d,(i,v,z,c) in terms():
    if d%L not in M:continue
    def powers(p,h):
       r,k={2:(48,4),3:(48,2),5:(96,2)}[p]
       if h<k:return [pow(p,h,L1)]
       return [pow(p,j,L1) for j in range(h,n+max(k,period[p]),r)]
    for a,b,e in product(powers(2,i),powers(3,v),powers(5,z)):
       ops+=1
       dct[d%L].add(a*b*e*c%L1)
 print('choices',len(M),ops,max(map(len,dct.values())),flush=True)
 out=set()
 for R in W:
    choices=[]
    for x,y in R:
        vals=defaultdict(list)
        for s,t in product(dct[x],dct[y]):
            vals[(s-t)%L1].append((s,t))
        choices.append(vals)
    for h in set.intersection(*map(set,choices)):
        for V in product(*(C[h] for C in choices)):
            if (1+sum(x for x,y in V)-2*h)%L1==0:out.add(V)
 found={tuple(sorted((k(x,L1),k(y,L1)) for x,y in row)) for row in out}
 print('Four odd labels',sorted(found))
 assert found=={
    ((-595,-3808),(2295,-918),(4725,1512)),
    ((-13125,-11340),(-85,1700),(9639,11424)),
    ((-4131,-1836),(-595,1700),(135,2430))}
 return found

def odd():
 B=set()
 for d,(i,*_) in terms():
  if not i:B.add(d%L)
 R=set()
 for x,y in product((u for u in B if u%3),B):
  if x%5==0 and y%5==0:continue
  z=(-1-x-y)%L
  if z not in B:continue
  W=tuple(sorted((x,y,z)))
  if any(gcd(f,g,3*5*119)==1 for f,g in combinations(W,2)):continue
  if any(sum(k(d,p)**2 for d in W)>p-1 for p in (7,17)):continue
  R.add(W)
 print('triples',len(R))
 M={d for W in R for d in W}
 n=576
 L1=32*27*5*gcd(2**n-1,3**n-1,5**n-1)
 assert L1%L==0 and pow(3,n+3,L1)==27 and pow(5,n+2,L1)==25
 G=defaultdict(set)
 for d,(i,v,z,c) in terms():
  if i or d%L not in M:continue
  for r in [v] if v<2 else range(v,n+3,48):
     for h in [z] if z<2 else range(z,n+2,96):
        G[d%L].add(c*pow(3,r,L1)*pow(5,h,L1)%L1)
 out=set()
 for X,Y,Z in R:
  for x,y in product(G[X],G[Y]):
     z=(-1-x-y)%L1
     if z in G[Z]:out.add(tuple(sorted(k(d,L1) for d in (x,y,z))))
 print('Eight odd labels',len(out),sorted(out))
 assert len(R)==37 and out=={(-4131,-595,4725)}

def verify():
    w=F(1,64)
    def c(b):return w-F(1,b*b)
    H=2*(c(56)+c(72)+c(136))-F(1,10**8)
    D=5*c(25)+4*c(125)
    Delta=2*(c(6)+c(102))
    U=F(2256,100000)
    R=[F(1,10**8)+F(6,16)+F(1,17)-1+F(j,7)+(52-7*j)*w-2*(j-1)*c(42) for j in (1,2)]
    assert H<7*c(56) and U<2*c(512) and Delta<c(21)
    assert max(R)-H < F('0.1668')+2*c(10)+c(20) < F('0.1668')+F('0.03516')
    assert max(R)<H+c(512)+13*c(25)
    assert max(R)<7*c(56)+c(102)+Delta+min(c(512)+10*c(25),U+D)
    assert R[0]<H+Delta+min(c(512)+10*c(125)+c(21),U+D+2*c(21))
    print('Allowances',R,'hit estimate',H)
    odd()
    W=filterraw()
    assert len(W)==18
    lift(W)
if __name__=='__main__':verify()

