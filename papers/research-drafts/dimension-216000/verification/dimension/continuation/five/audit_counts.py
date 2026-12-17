"""Independent checks from the constraints for the 5^5 family."""
from itertools import product
from math import gcd
from collections import Counter

fourthree=[]
for k,s,t,a in product((-1,1,3,5),range(1,7),(-21,21,-147,147),(-3,-1,1,3)):
 if (3+a*t)%5 or (3+2*a*s)%7:continue
 if (k+3*t)%5 not in (8%5,-4%5) or (k+6*s)%7 not in (8%7,-4%7):continue
 fourthree.append((k,s,t,a))
 for i,sign in product(range(1,7),(-1,1)):
  x=sign*3*5**i
  if x%7==s:
   assert (k-4+6*x+3*t)%16
print("three-intersection four tuples",fourthree)
A=(15,45,75,225,30,90,150,450)
B=(20,40,100,200)
Ds=(56,84,168,252,504)
low=[]
for T,R in product(range(1,8),range(0,51,25)):
 k=49-T-R
 if k < -7 or k%7==0:continue
 pairs=[(D,j) for D,j in product(Ds,(-2,-1,1,2)) if (j-7*D)%5==0 and (j-k*(D//7))%7==0]
 for cc in product(*(range(1+T//j**2) for D,j in pairs)):
  if sum(m*j**2 for (D,j),m in zip(pairs,cc))==T:
   low.append((T,k,[(D,j,m) for (D,j),m in zip(pairs,cc) if m]))
print("low-seven profiles",low)
assert len(low)==7
profiles=[]
def power(n,p):
 m=1
 while n%p==0:m*=p;n//=p
 return m
for t,k,D in product((1,2,3),(1,2),Ds):
 if t*k*k>7:continue
 types=[]
 for d in A+B:
  g=gcd(D,d)
  if g<3 or (g==3 and t==1) or (d in B and D%3 and g==4):continue
  u=next(v for v in range(-3,4) if (v-t*k*d)%7==0)
  n=t if g==3 else t//gcd(t,u)
  types.append((d,u,n))
 def extend(i,cost,rows):
  if i<len(types):
   d,u,n=types[i]
   for j in range((7*t-cost)//(n*u*u)+1):
    extend(i+1,cost+n*j*u*u,rows+[(d,u)]*(n*j))
   return
  for subset,prime in ((A,2),(B,3)):
   hits=[d*u for d,u in rows if d in subset]
   if not hits or (t*k+sum(hits))%power(D,prime):return
  profiles.append((t,k,D,cost,rows))
 extend(0,(t*k)**2,[])
print("seven initial count",len(profiles))
profiles=[(t,k,D,cost,rows) for t,k,D,cost,rows in profiles if sum(bool(u%t) for d,u in rows)<=t]
print("seven after character",profiles)
assert len(profiles)==4
profiles=[(t,k,D,cost,rows,s) for t,k,D,cost,rows in profiles for s in (-1,1) if cost<7*t or not (t*k+sum(d*u for d,u in rows)+s*t*D)%(7*D)]
print("seven survivors",profiles)
assert profiles==[(2,1,84,14,[(45,-1),(45,-1),(20,-2),(20,-2)],1)]
sols=[]
for j in (0,1):
 for a,b,c in product(range(-28,29),repeat=3):
  l=42+a+b+c
  if (l-21)**2+2*a*a+b*b+c*c+98>784: continue
  if (l%7,a%7,b%7,c%7)!=(3,2,4,4): continue
  if (a-7*84*j)%5 or (b-14*84*j)%5 or (c-14*84*j)%5:continue
  if j and (12*(l+2*7*84)-1)%5:continue
  sols.append((j,l,a,b,c))
print("vacuum",sols)
assert sols==[(0,17,-5,-10,-10)]
print("all clear")
