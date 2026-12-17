"""Pair the rank-eight blocks occurring with unequal spectral supports."""
from collections import defaultdict
from itertools import product
from math import gcd
from rank8 import intersections, data
from spectral import grouped

# Local ternary-block data, allowing zero contributions.
options=defaultdict(set)
for sig,eabs,kind,h,b,a,R,I,eps in intersections():
    v=tuple(sorted(h))
    for mod in (8,16):
        if len({j%mod for j in b})!=1:continue
        # In these cases rank8.intersections checks the eigenvalue
        # condition giving strict inequality in the squared bound.
        strict=(sig[:3]==(4,28,8) or sum(b)%35!=0)
        options[mod,min(v)].add((v,sig,eabs,b[0]%mod,sum(b),strict))

def fill(H,mod):
    if not H:
        yield ()
        return
    for v,s,e,r,t,g in options[mod,H[0]]:
        rest=list(H)
        try:
            for h in v:rest.remove(h)
        except ValueError:
            continue
        for tail in fill(tuple(rest),mod):
            yield ((s,e,r,t,g),)+tail

def shapes(a,b,rows):
    targets=set()
    for row in rows:
        k,h,l,c,t,e,v,g,o,n,x,y,i,m,j,*z=row
        if k not in (14,16):continue
        assert k==(16 if 3 in (a,b) else 14)
        r=P[i][3:3+j]
        low=tuple(x for x in r if x%3)
        H=tuple(x for x in r if x%3==0)
        assert gcd(315,P[i][3+j])==105
        assert all(z[i]for i in range(j)if r[i]%3)
        assert all(x%9 for x in r) and len(low) in (2,3,4)
        assert sum(z)%3==0 and sum(z)
        mod=8 if k==14 else 16
        # status.cpp normalizes the sign of ell at three.
        for e in (sum(z)//3,-sum(z)//3):
            for partition in fill(H,mod):
                if len({(s,n)for s,x,n,t,g in partition})!=1:continue
                if any(abs(e)not in x for s,x,n,t,g in partition):continue
                (mu,nu,c,moving),_,_,_,_=partition[0]
                modulus=(5 if a==1 else 1)*(7 if b==1 else 1)
                if (3*e+9*sum(t for s,x,n,t,g in partition))%modulus:continue
                if 4*e*e>c*len(low):continue
                if 4*e*e==c*len(low) and any(g for s,x,n,t,g in partition):continue
                if mu*mu+c==nu and (4*(6-mu)*sum(low)-2*e)%35:continue
                assert (mu,nu,c,moving)==(4,28,8,False)
                assert (4*sum(low)-e)%35
                targets.add((r,e))
    return targets

def pairtest(T,partners):
    preliminary=0
    for r,e in T:
        high=[x for x in r if not x%3]
        A=[x for x in r if x%3]
        for r2,e2 in T:
            if abs(e)!=abs(e2):continue
            s=e//e2
            H2=sorted(x*s for x in r2 if not x%3)
            A2=[x*s for x in r2 if x%3]
            if len(high)!=len(H2):continue
            if (4*(sum(A)+sum(A2))-e)%35:continue
            preliminary+=1
            mod=8 if len(r)==4 else 16
            for links in product(*(partners[x]for x in high)):
                if sorted(y for y,b in links)!=H2:continue
                if len({b%mod for y,b in links})==1:
                    raise AssertionError((r,e,r2,e2,links))
    return preliminary

if __name__=='__main__':
    tables=grouped()
    P=[None]+[tuple(map(int,l.split())) for l in open('shapes.dat')]
    _,partners,_=data()
    for a,b in [(1,3),(3,1),(3,3),(1,5),(5,1),(5,5)]:
        T=shapes(a,b,tables[a,b,1])
        print('rank eight',a,b,len(T),pairtest(T,partners),0)
