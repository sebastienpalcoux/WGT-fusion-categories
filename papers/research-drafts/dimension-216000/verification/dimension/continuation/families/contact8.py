"""Exact test of the compressed ternary matrix for 8 p^j contacts.
Orbit entries (n,v) are orbit size and unsigned vacuum coefficient.
The matrix uses indicators, with row weights (1,n_1,...,n_r).
"""
from math import isqrt
from itertools import product
from collections import Counter
from functools import lru_cache
PRIMES=[p for p in range(5,98) if all(p%d for d in range(2,isqrt(p)+1))]
TS={43:[6,7],61:[10,12],71:[10],73:[9,12],97:[12]}
def all_n(q):
 return sorted({m*t for t in TS[q] for m in (1,2,3) if m*t<=34})
def profiles(q,k,items=(),room=None):
 if room==None:room=35-(k-3)**2
 for n in all_n(q):
  for v in (1,2):
   if n*v*v>room or (items and (n,v)<items[-1]):continue
   out=items+((n,v),)
   yield out
   yield from profiles(q,k,out,room-n*v*v)
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def mul(A,x):return tuple(dot(y,x) for y in A)
def schur(A,i=0):
 c=A[i][i]
 return tuple(tuple(e*c-A[i][y]*A[x][i] for y,e in enumerate(row) if y!=i) for x,row in enumerate(A) if x!=i)
def psd(A,strict=False):
 while A:
  if A[0][0]<0:return False
  if not A[0][0]:
   if strict or any(A[0]):return False
   A=tuple(row[1:] for row in A[1:])
  else:A=schur(A)
 return True
def comp(A):return tuple(tuple(12*(i==j)-x for j,x in enumerate(r)) for i,r in enumerate(A))

@lru_cache(None)
def adj(n,v,m,w,k):
 bound=isqrt((36-n*v*v)*m//n)
 return tuple((x,n*x//m) for x in range(-bound,bound+1) if not n*x%m and (x+k*m*v*w)%3==0 and (n*x//m+k*n*v*w)%3==0)
from fractions import Fraction
def nulls(A):
 H=[list(map(Fraction,row)) for row in A]
 n=len(A)
 rank=0
 piv=[]
 free=[]
 for j in range(n):
  r=next((r for r in range(rank,n) if H[r][j]),None)
  if r==None:
   free.append(j);continue
  piv.append(j)
  H[rank],H[r]=H[r],H[rank]
  x=H[rank][j]
  H[rank]=[y/x for y in H[rank]]
  for r in range(n):
   if r==rank or not H[r][j]: continue
   x=H[r][j]
   H[r]=[a-x*y for a,y in zip(H[r],H[rank])]
  rank+=1
 from math import lcm
 for j in free:
  v=[0]*n
  v[j]=1
  for r,m in enumerate(piv):
   v[m]=-H[r][j]
  g=lcm(*(x.denominator for x in v))
  yield tuple(int(g*x) for x in v)
def row_list(q,k,items,d,i):
 n,v=items[i];a=9-k
 L=[]
 for j,(m,w) in enumerate(items):
  if i==j:
   L.append([(x,0) for x in range(1,12) if (x+k*m)%3==0 and a*x>=m*w*w and (12-a)*(12-x)>=m*w*w])
  else:L.append(adj(n,v,m,w,k))
 for row in product(*L):
  if (row[i][0]-6)**2+n*v*v+sum(x*y for x,y in row)>36:continue
  if (sum(x*t for (x,y),t in zip(row,d))-v)%q==0:
   yield tuple(x for x,y in row)
def all_A(q,k,items,d):
 rows=[list(row_list(q,k,items,d,i)) for i in range(len(items))]
 if not all(rows):return

 n=len(items)+1
 x=(1,)+d
 weights=(1,)+tuple(m for m,w in items)
 def loop(A):
  i=len(A)
  if i==n:
   if dot(mul(A,x),[u*w for u,w in zip(x,weights)])%(q*q)==0:
    yield A
   return
  for row in rows[i-1]:
   r=(-items[i-1][1],)+row
   if any(A[j][i]*weights[j]!=r[j]*weights[i] for j in range(1,i)):continue
   B=A+(r,)
   C=tuple(v[:i+1] for v in B)
   if psd(C) and psd(comp(C)):
    yield from loop(B)
 yield from loop(((9-k,)+tuple(-n*v for n,v in items),))
def proto(q,k,items,p):
 ds=[[8*p**j*((-1)**((k*v*8*p**j)%3-1)) for j in (1,2) if any(n%t==0 and p**j*t>=q-1 and n//t in (1,2,3) for t in TS[q])] for n,v in items]
 for d in product(*ds):
  if any(d[i]>d[i+1] and items[i]==items[i+1] for i in range(len(items)-1)):continue
  if (9-k-sum(s*n*v for s,(n,v) in zip(d,items)))%q==0:yield d
def all_sols(q,B=None):
 for p in PRIMES:
  if p>=q:break
  if B and p!=B:continue
  for k in (-2,-1,1,2,4,5,7,8):
   for items in profiles(q,k):
    for d in proto(q,k,items,p):
     w=(1,)+tuple(x*n for x,(n,v) in zip(d,items))
     for A in all_A(q,k,items,d):
      vec=list(nulls(A))
      if any(dot(v,w)%9 for v in vec):continue
      yield p,k,items,d,A,vec


if __name__=="__main__":
 for q in TS:
  counts=Counter()
  for p,k,it,d,A,vec in all_sols(q):
   counts[p]+=1
   assert all(not any(mul(A,v)) for v in vec)
   assert any(v[0]%p!=0 for v in vec)
  print('q =',q,', (p,count) =',sorted(counts.items()))
