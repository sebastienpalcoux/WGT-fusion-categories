"""Unrestricted simultaneous 7,11 using packet product moments."""
from check711 import *
def ds(r):return [d*2**x*3**y for d,x,y in r]
def fs(r):
    counts=Counter(r)
    least=sum(c%2 for t,c in counts.items() if k(t)==1)
    most=6-sum(c%2 for t,c in counts.items() if k(t)==-1)
    m=sum(c for t,c in counts.items() if k(t)==1)
    return max(least,6-most)<=min(m,6-m)
def den(r,w,t,i,j):
 x=r[i];y=r[j]
 d=gcd(ds(r)[i],ds(r)[j])
 return d, (11 if x[0]==y[0]==1 else 1)*prod(p for a,m,p in [(1,w,2),(2,t,3)] if m>>i&1 and x[a]>=y[a] or m>>j&1 and y[a]>=x[a])
def range1(r,w,t,i,j):return (2*den(r,w,t,i,j)[0]-1)//(7*den(r,w,t,i,j)[1])
def moments(r,w,t,i,twice=True):
    T=[den(r,w,t,i,j)for j in range(6)]
    D=ds(r)
    C=[signed(v) for v in r]
    # a_j=(d_i−chi_j(i))/7 ∈ (d_i/g_j)*l_j Z 
    Q=[D[i]//d*l for d,l in T]
    Y=[range(1,range1(r,w,t,i,j)+1)for j in range(6)]
    P=[]
    U=[]
    for j in sorted(range(6),key=lambda j:-len(Y[j])):
        if prod(len(Y[k]) for k in P)<prod(len(Y[k]) for k in U):P.append(j)
        else:U.append(j)
    def pairs(W):
        for v in product(*(Y[j]for j in W)):
            L=[Q[j]*u for j,u in zip(W,v)]
            yield sum(C[j]*u for j,u in zip(W,L)),sum(C[j]*u*u for j,u in zip(W,L))if twice else 0,tuple(L)
    if prod(len(Y[k]) for k in P)>prod(len(Y[k]) for k in U):P,U=U,P
    A=defaultdict(list)
    for x,y,L in pairs(P):A[x,y].append(L)
    for x,y,L in pairs(U):
        for R in A.get((-x,-y),()):
            yield tuple(v for i,v in sorted(zip(U+P,L+R)))
def audit(R,j):
 H=smallsq(R,j,80)
 assert sorted(H)==pairs(j)
 C=sorted(set((r,w,t) for K in H.values()for r,w,t in K if fs(r)))
 print('Index',j,'profiles after indicator',len(C))
 stats=Counter()
 for r,w,t in C:
    D=ds(r)
    mn=min(77*2**x*3**y for x,y in H if (r,w,t)in H[x,y])
    plan=sorted((prod(range1(r,w,t,i,h)for h in range(6)),i)for i in range(6)
                if D.count(D[i])==1 and D[i]**2<mn)
    for a,(cost,i)in enumerate(plan):
        assert cost<=3*10**9
        sol=list(moments(r,w,t,i))
        if not sol:
            stats[a+1,2]+=1;break
        if D[i]**3<mn and all(sum(signed(d)*u**3 for d,u in zip(r,v))for v in sol):
            stats[a+1,3]+=1;break
    else:raise AssertionError((j,r,w,t))
 print('Eliminations by (row tested, last moment)',sorted(stats.items()))

def main():
 if not __debug__:raise SystemExit('Enable assertions.')
 R=set(first())
 m=36
 for n in [180,360,720]:
    R=lift(R,m,n)
    m=n
 assert len(R)==150
 R0=R
 for n in (720,1440,2880,8640,25920,77760):
    if m<n:R=lift(R,m,n)
    m=n
    R={r for r in R if eleven(r,1) or eleven(r,2)}
    a,b=L(n)[1:]
    small=[min([z*2**x*3**y for z,x,y in r if x<a and y<b]or[0])for r in R]
    print('Period',n,'thresholds',a,b,'rows',len(R),'without exact term',small.count(0),'max exact minimum',max(small))
 assert small and min(small)>0 and max(small)<=21384
 assert 21384**6<min(77*2**81*3**3,77*2**6*3**81)
 for j in (1,2):audit(R0,j)
 print('Both packet indices excluded for all exponents.')

if __name__=='__main__':main()
