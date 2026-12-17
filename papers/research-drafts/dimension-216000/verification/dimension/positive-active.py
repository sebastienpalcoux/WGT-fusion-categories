"""Positive quotient at 108000 squared. Rank-nine critical block list."""
from itertools import product
alphabet = {(-2)**i*(-5)**j for i in range(6) for j in range(4) if i+j}
def h(x): return (x&-x).bit_length()-1
# The last array has signed values of k before undoing the signs of degrees.
def enumerate_rank9():
 for u,v,w in product(alphabet,repeat=3):
    if v>w: continue
    if 2*(v+w)%u or (u-w)%(3*v) or (u-v)%(3*w): continue
    c=v+w-u
    if c not in alphabet or h(c) not in [3,4]: continue
    if not {4,-8}.intersection((u,v,w)):continue
    if max(map(h,(u,v,w)))>4: continue
    if -2 in (u,v,w):continue
    r=((2*v+2*w-u)//u,(u-w)//v,(u-v)//w)
    for marked in product([0,1],repeat=3):
      a=(u,v,w)
      if not any(m and l in (4,-8) for l,m in zip(a,marked)):continue
      if any(h(x)>=h(c) and m or h(x)>3 and m or h(x)<1 and not m or t%2==0 and m for x,m,t in zip(a,marked,r)):continue
      klist=[]
      for k in product(*[range(-31,32,2) if m else [0] for m in marked]):
        if any(m and t%5==0 for m,t in zip(marked,k)):continue
        y,z,t=[x*(1<<h(a)) for x,a in zip(k,a)]
        if (y*y+2*z*z+2*t*t)>1020:continue
        if len(set(r%5 for r,m in zip((y,-2*z,-2*t),marked) if m))!=1:continue
        if any(s%(1<<h(x)) for s,x in zip((y+2*z+2*t,y+2*z-t,y-z+2*t,y-z-t),(u,v,w,c))):continue
        if sum(k)>0 or sum(k)==0 and k>(0,0,0): klist.append(k)
      if klist: yield a,c,r,marked,klist
if __name__=='__main__':
 for row in enumerate_rank9(): print(*row)
