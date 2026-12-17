"""Seventh neutral high orbit test. Each low type is (degree, entry, total count).
Uses only exact integer arithmetic and necessary conditions, including the
bounds on traces from a nontrivial inertia character of order two or three.
"""
from itertools import product
from math import gcd
A=(15,45,75,225,30,90,150,450)
B=(20,40,100,200)
H=(56,84,168,252,504)
def units(t,k,d):
 return (t*k*d+3)%7-3
def count(a):return sum(m*x*x for d,x,m in a)
def charge(a):return sum(m*d*x for d,x,m in a)
def part(d,r):
 a=1
 while d%r==0:a*=r;d//=r
 return a
def opts(L,t,k,D,r):
 opts=[]
 for d in L:
  g=gcd(d,D)
  if g<3:continue
  if g==3 and t==1:continue
  if g==4 and r==3 and D%3:continue
  x=units(t,k,d)
  z=t//gcd(t,x)
  if g==3:z=t
  opts.append((d,x,z))
 def subsets(i,room,a=()):
  for j in range(i,len(opts)):
   d,x,m=opts[j]
   c=x*x*m
   for n in range(1,room//c+1):
    b=a+((d,x,m*n),)
    if not (t*k+charge(b))%part(D,r):yield b
    yield from subsets(j+1,room-n*c,b)
 yield from subsets(0,7*t-(t*k)**2-t)
def pairs():
 for t,k in ((1,1),(1,2),(2,1),(3,1)):
  for D in H:
   for a,b in product(opts(A,t,k,D,2),opts(B,t,k,D,3)):
    r=7*t-(t*k)**2-count(a)-count(b)
    if r>=0:yield t,k,D,a,b,r

def checks():
 data=list(pairs())
 print("Joint low profiles after budget and transport",len(data))
 data=[(t,k,D,a,b,r) for t,k,D,a,b,r in data
     if t==1 or sum(m for d,x,m in a+b if x%t)<=t]
 print("After nontrivial character test",len(data))
 data=[(t,k,D,a,b,r,s) for t,k,D,a,b,r in data for s in (1,-1)
     if r or (t*k+charge(a+b)+s*t*D)%(7*D)==0]
 print("After the saturation congruence",data)
 assert data==[(2,1,84,((45,-1,2),),((20,-2,2),),0,1)]
 sols=[]
 for j in (0,1):
  for l,a,b,c in product(range(-4,49,7),range(-26,28,7),range(-24,28,7),range(-24,28,7)):
   if l-a-b-c!=42 or (l-21)**2+2*a*a+b*b+c*c+98>784:continue
   if (a-7*84*j)%5 or (b-14*84*j)%5 or (c-14*84*j)%5:continue
   if j and (12*(l+2*7*84)-1)%5:continue
   sols.append((j,l,a,b,c))
 print("Vacuum solutions",sols)
 assert sols==[(0,17,-5,-10,-10)]

if __name__=="__main__":
 checks()
