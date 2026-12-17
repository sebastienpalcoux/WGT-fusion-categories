"""Six fours with a single sparse prime on {2,3,5,q}."""
from collections import defaultdict
from itertools import product
from math import gcd, prod
import os
from pathlib import Path
import subprocess
import tempfile


def modulus(bases,n):
    h={}
    for p in bases:
        u=gcd(*(r**n-1 for r in bases if r!=p))
        h[p]=0
        while u%p==0:
            u//=p
            h[p]+=1
    L=gcd(*(r**n-1 for r in bases))*prod(p**h[p]for p in bases)
    for p in bases:
        assert h[p]>=1 and pow(p,h[p]+n,L)==pow(p,h[p],L)
    return L,h


def odd(q,n,m,g,rows):
    L,h=modulus((3,5,q),n)
    assert n%m==0 and all(h[r]>=g.get(r,0) for r in h)
    def choices(r,x,minimum=1,step=1):
        end=n+max(minimum,h[r])
        if x is None:return range(minimum,end,step)
        if x<g[r]:return (x,)
        return range(x,end,m)
    out=set()
    if rows is None:
        rows=[(s,t,s*t,None,None,None,None,None)for s,t in product((-1,1),repeat=2)]
    for s,t,u,a0,b0,c0,d0,e0 in rows:
        Z=defaultdict(list)
        for d,e in product(choices(3,d0,3),choices(5,e0)):
            z=u*pow(3,d,L)*pow(5,e,L)%L
            if (z+1)%q==0:Z[z].append((d,e))
        for b in choices(q,b0,3,2):
            B=pow(q,b,L)
            for a in choices(5,a0):
                x=s*B*pow(5,a,L)%L
                if (1+x)%3:continue
                for c in choices(3,c0):
                    y=t*B*pow(3,c,L)%L
                    if (1+y)%5:continue
                    for d,e in Z.get((-1-x-y)%L,()):
                        out.add((s,t,u,a,b,c,d,e))
    print('Odd triples',q,n,h,len(out))
    return n,h,out


def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    for q in (11,13):
        L,h=modulus((2,3,5,q),60)
        assert L==6814407600 and h=={2:4,3:2,5:2,q:1}
        stage=(1,{},None)
        for n in (60,180,360,360*q,360*q*q):
            stage=odd(q,n,*stage)
        rows=stage[-1]
        if q==13:
            assert not rows
        else:
            assert rows and all((s,t,u)==(1,-1,-1) and b%90==45
                and all(v==43560 for v in (a,c,d,e))for s,t,u,a,b,c,d,e in rows)
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'sat479'
        source=Path(__file__).with_suffix('.cpp')
        extra=['-fsanitize=undefined','-fno-sanitize-recover=all'] if os.getenv('RANK_SANITIZE') else []
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',*extra,source,'-o',exe],check=True)
        out=subprocess.run([exe],check=True,capture_output=True,text=True).stdout.splitlines()
    assert len(out)==2
    for q,line in zip((11,13),out):
        p,r,n,m=map(int,line.split())
        assert p==5 and q==r and n>0 and m==0
        print('Signed shifts',q,n,m)


if __name__=='__main__':verify()
