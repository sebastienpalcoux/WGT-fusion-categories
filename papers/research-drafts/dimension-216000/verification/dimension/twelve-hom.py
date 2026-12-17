from itertools import product, permutations
from functools import lru_cache

def dot(x,y): return sum(a*b for a,b in zip(x,y))
def mv(A,x): return tuple(dot(row,x) for row in A)
def mm(A,B): return tuple(mv(tuple(zip(*B)),row) for row in A)
def scale(A,t): return tuple(tuple(t*x for x in row) for row in A)
def eye(n): return tuple(tuple(int(i==j) for j in range(n)) for i in range(n))
def trace(A): return sum(row[i] for i,row in enumerate(A))
def nz(A): return any(any(row) for row in A)
def norm(c,m): return sum(2*x*x//t for x,t in zip(c,m))
def opts(u,t):
    if u==2 and t==2: return (-1,2)
    return (t,-2*t)
def matrices(m):
    r=len(m)
    G=[g for g in permutations(range(r)) if tuple(m[j] for j in g)==m]
    seen=set()
    A=[[0]*r for _ in m]
    def rec(i):
        if i==r:
            M=tuple(map(tuple,A))
            if M in seen or mm(mm(M,M),M)!=scale(M,9): return
            H=[]
            for g in G:
                B=tuple(tuple(M[j][k] for k in g) for j in g)
                seen.add(B)
                if B==M: H.append(g)
            yield M,H
            return
        for row in product(*(opts(m[i],t) for t in m[i:])):
            A[i][i:]=row
            if m[i]*norm(A[i],m)>18: continue
            for j in range(i+1,r): A[j][i]=A[i][j]*m[i]//m[j]
            yield from rec(i+1)
    yield from rec(0)

def parity(A,m):
    for i,(row,u) in enumerate(zip(A,m)):
        if u==1: continue
        h=sum((x-int(i==j))%2 for j,(x,t) in enumerate(zip(row,m)) if t==2)
        if h not in (0,4): return False
    return True
def act(m,M,s):
    r=len(m)
    G=tuple(tuple((9*int(i==j)+3*s*x)*m[i]
                  for j,x in enumerate(row)) for i,row in enumerate(M))
    if not nz(G): return [()]
    choices=[[x for x in range(-6,7) if (x-t)%3==0 and x*x<=G[j][j]]
             for j,t in enumerate(m)]
    def inner(c,d): return sum(2*x*y//t for x,y,t in zip(c,d,m))
    rows=[]
    for c in product(*choices):
        if mv(tuple(zip(*M)),c)!=tuple(3*s*x for x in c): continue
        for t in (1,2):
            if any(t*x%u for x,u in zip(c,m)): continue
            h=t*norm(c,m)
            if h%6==0 and s*(3-h//6) in opts(t,t): rows.append((c,t))
    def rec(R,i,Y):
        if not nz(R):
            A=tuple(tuple(s*(3*int(j==k)-w*inner(c,d)//6)
                      for k,(d,w) in enumerate(Y)) for j,(c,t) in enumerate(Y))
            if parity(A,[t for c,t in Y]): yield Y
            return
        for j in range(i,len(rows)):
            c,t=rows[j]
            if any(a[l]<t*c[l]**2 for l,a in enumerate(R)): continue
            T=tuple(tuple(a-t*x*y for a,y in zip(row,c))
                    for row,x in zip(R,c))
            if any(T[l][l]*T[k][k]<T[l][k]**2
                   for l in range(r) for k in range(l)): continue
            for d,w in Y:
                h=-s*inner(c,d)
                if t*h%6 or w*h%6: break
                if t*h//6 not in opts(w,t) or w*h//6 not in opts(t,w): break
            else: yield from rec(T,j,Y+((c,t),))
    return list(rec(G,0,()))

D=[2**i*5**j for i in range(6) for j in range(4) if i+j]
D=[a if a%3==1 else -a for a in D]
def degrees(M,H):
    n=len(M)
    for i in range(n):
        if i!=min(g[i] for g in H): continue
        p=[i]+[j for j in range(n) if j!=i]
        G=[g for g in H if g[i]==i]
        k=p[-1]
        @lru_cache(None)
        def can(s): return [x for x in D if (s+M[k][k]*x)%(9*x)==0]
        for u in product(D,repeat=n-2):
            X=[0]*n
            for j,x in zip(p,(4,)+u): X[j]=x
            for t in can(dot(M[k],X)):
                X[k]=t
                if any(dot(row,X)%(9*y) for row,y in zip(M,X)): continue
                a=tuple(X)
                if all(tuple(a[j] for j in g)>=a for g in G): yield a


def profiles():
    count=0
    for n,p in [(3,0),(1,1),(6,0),(4,1),(2,2),(0,3),(1,4),(0,6)]:
        m=(1,)*n+(2,)*p
        for M,H in matrices(m):
            if mm(M,M)!=scale(eye(len(m)),9):
                continue
            if not parity(M,m): continue
            pairs=[(u,v) for u,v in product(act(m,M,1),act(m,M,-1))
                   if 3*(len(u)-len(v))==trace(M)]
            if not pairs: continue
            for a in degrees(M,H):
                for U,V in pairs:
                    T=(scale(eye(len(m)),3)+tuple(c for c,t in U)
                       +scale(tuple(c for c,t in V),-1))
                    b=mv(T,a)
                    if any(x%3 or x//3 not in D for x in b): continue
                    f=tuple(x//3 for x in b)
                    if 4 not in f[:len(m)]: continue
                    yield m,M,a,U,V,f

def gauss(C,N,p=5):
 A=[list(r) for r in C]
 piv={}
 for i in range(N):
  r=next((j for j,w in enumerate(A) if w[i]%p),None)
  if r==None:continue
  v=A.pop(r)
  v=[x*pow(v[i],-1,p)%p for x in v]
  A=[[(x-y*w[i])%p for x,y in zip(w,v)] for w in A]
  piv[i]=v
 free=[i for i in range(N) if i not in piv]
 for u in product(range(p),repeat=len(free)):
  if not any(u):continue
  x=[0]*N
  for i,y in zip(free,u):x[i]=y
  for i,r in reversed(piv.items()):x[i]=-dot(r,x)%p
  yield tuple(x)

def dy(v):
 return v&-v

def active(m, U):
 return tuple(tuple(t*c[i]//m[i] for c,t in U) for i in range(len(m)))

def allow(d,mask,s):
 m,M,a,U,V,f=d
 D=U if s==1 else V
 j=len(m)+(0 if s==1 else len(U))
 act=f[j:j+len(D)]
 Q=active(m,D)
 da=[x*b for x,b in zip(a,mask)]
 low=[i for i,((r,t),x) in enumerate(zip(D,act))
      if x%8 and dot(r,da)//dy(x)%2]
 for h in range(len(m)):
  if a[h]!=4 or not mask[h]:continue
  if not any((Q[h][i]*dy(act[i]))%8 for i in low):return False
 if any(y%4 for y in f):return True
 for z in product([0,1],repeat=len(low)):
  r=[0]*len(act)
  for j,b in zip(low,z):r[j]=b
  q=mv(Q,r)
  if any(t%2 for t,y in zip(q,a) if y%8==0):continue
  if any(t%2==0 for t,y,b in zip(q,a,mask) if y==4 and b):continue
  if all((dot(c,q)//3)%2==0 for c,t in D):return True
 return False

@lru_cache(None)
def vec(d,mask,s,):
 m,M,a,U,V,f=d;n=len(m)
 c=U if s>0 else V
 act=f[n:n+len(U)] if s>0 else f[n+len(U):]
 rows=[list(r) for r in M]
 for i in range(n):rows[i][i]-=3*s
 for i,(v,b) in enumerate(zip(a,mask)):
  if b or (v%8==0 and v%32):continue
  rows.append([int(k==i) for k in range(n)])
 for i,((r,t),v) in enumerate(zip(c,act)):
  if v%8 or not v%32 or (t==1 and not (allow(d,mask,1) or allow(d,mask,-1))):rows.append(r)
 return tuple(gauss(rows,n))
def cases(d,):
 m,M,a,U,V,f=d;n=len(m)
 rows=[*list(M),*(q for q,t in U+V)]
 for mask in product((0,1),repeat=n):
  if not any(y and v==4 for y,v in zip(mask,a)):continue
  if any(y and (not v%16 or v==-2 or v%8==0 and v%5==0) for y,v in zip(mask,a)):continue
  da=[v*y for v,y in zip(a,mask)]
  if any(dot(row,da)%(v&-v) for row,v in zip(rows,f)):continue
  inds=[i for i,(y,v) in enumerate(zip(mask,a)) if y]
  poss={s:set(tuple(x[i] for i in inds) for x in vec(d,mask,s)) for s in (1,-1)}
  both=poss[1]&poss[-1]
  for s in (1,-1):
   if any((dot(row,a)-3*s*x)%5 for row,x in zip(M,a)):
    poss[s]=both
  wanted=poss[1]|poss[-1]
  if not wanted:continue
  cs=[]
  for v,y in zip(a,mask):
   if not y:cs.append([0]);continue
   t=v&-v
   cs.append(sorted((b for b in range(-23,24) if (b-t)%(2*t)==0 and b*b<=576),key=abs))
  def ids():
   for key in wanted:
    if not any(a[i]==4 and b for i,b in zip(inds,key)):continue
    choices=list(cs)
    for i,b in zip(inds,key):
     choices[i]=[z for z in choices[i] if z%5==b]
    if any(not x for x in choices):continue
    if sum(t*x[0]**2 for t,x in zip(m,choices))>576:continue
    for v in product(*choices):
     if any(dot(row,v)%dy(y) for row,y in zip(rows,f)):continue
     if sum(t*x**2 for t,x in zip(m,v))>=576:continue
     if any(not y%32 and dot(row,v) for row,y in zip(rows,f)):continue
     yield (key in both,v)
  ret=list(ids())
  def same(v):
   for X in (v,da):
    if len({dot(M[i],X)//(a[i]&-a[i])%2 for i in inds})!=1:return False
   return all(dot(M[i],v)//(a[i]&-a[i])%2==dot(M[i],da)//(a[i]&-a[i])%2 for i in inds)
  ret=[(b,v) for b,v in ret if same(v)]
  if ret:yield (mask,ret)

def verify(d,mask,ret):
 m,M,a,U,V,f=d
 n=len(a)
 mark=[i for i,b in enumerate(mask) if b]
 b=sorted(a)
 if m==(1,2,2,2,2) and a[0]==4:
  typ=1
  assert len(mark)==2 and all(a[i]==4 for i in mark)
  q=next(x for x in a if x!=4)
  assert q in [-8,16,40,-80,-200,400,1000,-2000]
  assert b==sorted([4,4,q,q,q])
 elif m==(1,2,2,2,2):
  typ=2
  assert a[0]==16 and b==[-8,-8,4,4,16]
  assert len(mark)==2 and all(a[i]==4 for i in mark)
 else:
  assert m==(2,)*6
  typ=3 if len(mark)==3 else 4
  assert a.count(4)==3
  q=next(x for x in a if a.count(x)==2)
  if typ==3:
   assert q in [-8,40,-200,1000] and all(a[i]==4 for i in mark)
  else:
   assert q in [-20,100,-500] and sorted(a[i] for i in mark)==sorted([4,4,q,q])
  assert b==sorted([4,4,4,q,q,-2*q])
 for s in [1,-1]:
  assert not allow(d,mask,s)
  assert not any(all(x[i]==0 for i in mark) for x in vec(d,mask,s))
 if typ==1:
  assert all(M[i][j]==m[j] for i in mark for j in mark)
  assert all(abs(v[0])<20 for _,v in ret)
 if typ==3: assert all(M[i][j]==-1 for i in mark for j in mark)
 if typ in (2,4):
  C=[tuple(M[i][j] for j in mark) for i in mark]
  assert not any(gauss(C,len(mark)))
 if typ in (1,3) and q%5==0:
  Z=eye(n)+M+tuple(c for c,t in U+V)
  G=[r for r,x in zip(Z,a+f) if x%5==0]
  assert all(len({x[i] for i in mark})==1 for x in gauss(G,n))
  for _,v in ret:
   if len({v[i]%5 for i in mark})>1 and sum(t*x*x for t,x in zip(m,v))>=176:continue
   assert typ==3
   assert not any(all((x[i]-v[i])%5==0 for i in mark) for x in vec(d,mask,1))
   high=[c for i,(c,t) in enumerate(V,n+len(U)) if dy(f[i])==16]
   assert len(high)==1
   assert not any(not dot(high[0],x)%5 and all((x[i]-v[i])%5==0 for i in mark) for x in vec(d,mask,-1))
 if typ==2 or typ==1 and q==16 or typ==3 and q==-8:
  assert all(x%5!=0 and abs(x) in (4,8,16) for x in f)
  for s,D in [(1,U),(-1,V)]:
   off=n if s>0 else n+len(U)
   high=[c for i,(c,t) in enumerate(D,off) if f[i]==16]
   assert len(high)==(3 if typ==1 else (s==1) if typ==2 else 1)
   if typ==1:
    B=mm(tuple(c for c,t in D),active(m,D))
    H=[i for i in range(len(D)) if f[off+i]==16]
    assert all(D[i][1]==2 for i in H)
    assert all(s*(3*int(i==j)-B[i][j]//3)==(-1 if s==1 else 2-3*int(i==j)) for i in H for j in H)
   if typ==2: assert M[0][0]==1
   for _,v in ret:
    sols=[x for x in vec(d,mask,s) if all((x[i]-v[i])%5==0 for i in mark)]
    assert sols
    for x in sols:
     if high:
      vals={dot(c,x)%5 for c in high}
      assert len(vals)==1 and 0 not in vals
     else: assert x[0]%5!=0
 if typ==1 and q==-8:
  assert all(any((dot(row,a)-s*3*y)%5 for row,y in zip(M,a)) for s in (-1,1))
  F=tuple(mask)
  Y=tuple((2 if i==0 else -1)*b for i,b in enumerate(mask))
  assert mv(M,F)==tuple(3*t if h else 0 for t,h in zip(F,mask))
  assert mv(M,Y)==tuple(3*(1-h) for h in mask)
  for s,D in [(1,U),(-1,V)]:
   off=n if s>0 else n+len(U)
   active_deg=f[off:off+len(D)]
   assert all(t==2 for c,t in D)
   assert active_deg.count(-8)==3
   assert all(dot(c,Y)==3*int(y==-8) for (c,t),y in zip(D,active_deg))
   for _,v in ret:
    sols=[x for x in vec(d,mask,s) if all((x[i]-v[i])%5==0 for i in mark)]
    assert sols
    for x in sols:
     assert all(dot(c,x)%5 for (c,t),y in zip(D,active_deg) if y==-8)
  assert mv(M,a)==tuple(-36 if i==0 else 36*b for i,b in enumerate(mask))
  for _,v in ret:
   a1,a2=(v[i]//4 for i in mark)
   assert (a1,a2) in [(3,1),(-3,-1),(1,-3),(-1,3)]
 if typ==4:
  for both,v in ret:
   assert not both and not any(all((x[i]-v[i])%5==0 for i in mark) for x in vec(d,mask,1))
   assert len({v[i] for i in mark if a[i]==4})==1
   assert all(abs(v[i])==4 for i in mark)
   assert all(v[i]==-v[j] for i in mark for j in mark if a[i]!=a[j])
 if typ==4:
  # Signed orbit matrices in the type IV proof.
  H=[i for i in mark if a[i]==4]
  R=[next(j for j,x in enumerate(M[i]) if x==2) for i in H]
  WZ=sorted([i for i,x in enumerate(mask) if not x],key=lambda i:a[i]!=4)
  I=H+R+WZ
  assert len(set(I))==6
  assert tuple(a[i] for i in I)==(4,4,q,q,4,-2*q)
  for j,i in enumerate(I):
   assert tuple(M[i][l] for l in I)==tuple(3*(k==(2,3,0,1,5,4)[j])-1 for k in range(6))
  rows={(t,dot(row,a)//(-3),tuple(row[i] for i in I)) for row,t in V}
  assert len(V)==5
  assert rows=={
   (2,q,(-1,2,2,-1,-1,2)),
   (2,-2*q,(-1,-1,2,2,2,-1)),
   (2,-8,(2,2,-1,-1,2,-1)),
   (2,q,(2,-1,-1,2,-1,2)),
   (1,-8,(2,2,2,2,2,2))}

 return typ

def run():
 cnt=[0]*5
 for i,d in enumerate(profiles()):
  cnt[0]+=1
  for mask,ret in cases(d):
   t=verify(d,mask,ret)
   cnt[t]+=1
   print(i,t,d[0],d[2],mask)
 print('full, then I, II, III, IV:',cnt)
if __name__=='__main__':run()

