"""Use the neutral kernel as the image of the remaining high orbits."""
from columns import dot,psd
from collections import Counter
from math import isqrt
import sys

def read():
    with open('systems.mat')as f:
        for line in f:
            r,c,*w=map(int,line.split());m=r+c
            s,t=w[:r],w[r:m]
            C=[w[i:i+m] for i in range(m,len(w),m)]
            yield s,t,C

def decompose(s,t,C,mixed):
    r,c=len(s),len(t);m=r+c
    if mixed and (r < 2 or all(x%3==0 for x in s)): return
    assert max(t) <= 2
    prod=[[sum(C[i][k]*C[k][j] for k in range(m)) for j in range(m)]for i in range(m)]
    assert all(prod[h][j]==81*(h==j) for h in range(r,m) for j in range(m))
    R=[[4*(81*(i==j)-prod[i][j]) for j in range(r)] for i in range(r)]
    if not any(any(z) for z in R):
        if max(s)<=2:yield ()
        return
    if any(R[i][j]%(9*s[j]) for i in range(r) for j in range(r)):return
    R=[[R[i][j]//(9*s[j]) for j in range(r)] for i in range(r)]
    def cols(b,u=(),q=36):
        i=len(u)
        if i==r:
            if all(sum(u[j]*row[j]for j in range(r))==0 for row in C):
                yield b,u
            return
        d=2 if b%2 or s[i]%2 else 1
        l=isqrt(min(R[i][i]//b,q//(s[i]*b)))
        for x in range(-(l//d)*d,l+1,d):
            if s[i]%3 and x%3!=2:continue
            yield from cols(b,u+(x,),q-b*s[i]*x*x)
    sizes = (1,2,3,6,9,18) if mixed else (1,2,3,6)
    options=[v for b in sizes for v in cols(b)]
    base=next(i for i,x in enumerate(s) if x%3)
    def rec(A,B,start):
        if A[base][base]==0:
            if not any(any(x)for x in A):yield B
            return
        for i in range(start,len(options)):
            b,u=options[i]
            Q=[[a-b*u[j]*u[k] for k,a in enumerate(row)]for j,row in enumerate(A)]
            if psd(Q):
                yield from rec(Q,B+((b,u),),i)
    yield from rec(R,(),0)

def export(mixed):
    with open('augmented.mat','w') as g:
        counts=Counter()
        for s,t,C in read():
            r=len(s);c=len(t)
            for W in decompose(s,t,C,mixed):
                F=[u[:r]for u in C[:r]]
                U=[tuple(2*C[i][h+r]//(3*t[h])for i in range(r)) for h in range(c)]
                v=tuple(t)+tuple(b for b,u in W)
                V=U+[u for b,u in W]
                complete=all(b*dot(u,u,s)==36 for b,u in W)
                counts[(sum(s),r,complete,c,len(W))]+=1
                print(r,c,len(W),*s,*v,*sum(F,[]),*sum(V,()),file=g)
        print("Systems with additional orbits recorded", sum(counts.values()))
        assert sum(counts.values()) == (595 if mixed else 588)

if __name__=='__main__':export(sys.argv[1] == 'mixed')
