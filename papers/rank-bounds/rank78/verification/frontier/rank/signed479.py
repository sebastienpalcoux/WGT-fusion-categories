"""An absolute bound from five signed positions with two packets."""
from collections import defaultdict
from functools import cache
from fractions import Fraction
from itertools import product
from math import prod, lcm, isqrt
from pathlib import Path
import subprocess
import tempfile

periods={5:(60,120,360,1080,5400,27000,54000,162000,324000),
         11:(60,120,360,1080,3240,9720,106920,213840,641520)}
counts={(11,1,5):(502,299,64,65,64,63,60,59,53),
        (11,2,5):(489,297,62,63,62,61,58,57,51),
        (13,1,5):(104,129,56,56,49,50,45,46,46),
        (5,1,11):(744,161,53,53,52,52,49,37,37)}
exponents={(11,1,5):65,(11,2,5):59,(13,1,5):63,
           (5,1,11):35}

def isprime(p):
    return p>1 and all(p%d for d in range(2,1+isqrt(p)))

@cache
def level(n,r):
    bases=(2,3,r)
    H=[]
    W=1
    for p in bases:
        c=1
        while all(pow(q,n,p**c)==1 for q in bases if p!=q):
            c+=1
        W*=p**(c-1)
        H.append(max(1,c-1))
    W=lcm(W,*(i+1 for i in range(1,n+1)
             if n%i==0 and i+1 not in bases and isprime(i+1)))
    assert all(pow(q,h+n,W)==pow(q,h,W) for q,h in zip(bases,H))
    return tuple(H),W

def initial(exe,q,j,r):
    assert level(60,r)==(((4,2,2),6814407600) if r==5 else ((4,2,1),1362881520))
    length=6
    output=subprocess.run([str(exe),str(q),str(j)],capture_output=True,text=True,check=True)
    rows=set()
    for line in output.stdout.splitlines():
        v=list(map(int,line.split()))
        assert len(v)==5*length
        rows.add(tuple(tuple(v[i:i+length]) for i in range(0,len(v),length)))
    assert len(rows)==len(output.stdout.splitlines())
    print(output.stderr.strip())
    return rows

def lift(q,j,r0,rows):
    old=60
    H,prior=level(old,r0)
    sizes=[len(rows)]
    for n in periods[r0][1:]:
        G,L=level(n,r0)
        assert n%old==L%prior==0 and all(x<=y for x,y in zip(H,G))
        @cache
        def terms(z):
            ex=[]
            for i,h in enumerate(G):
                u=z[i]
                ex.append([u] if u<H[i] else range(u,h+n,old))
            out=defaultdict(list)
            for a,b,c in product(*ex):
                d=pow(2,a,L)*pow(3,b,L)*pow(r0,c,L)*7**z[3]*q**z[4]%L
                out[d*z[-1]%L].append((a,b,c,*z[3:]))
            return out
        new=set()
        for row in rows:
            cols=tuple(map(terms,row))
            x,y,z=sorted(range(3),key=lambda i:len(cols[i]))
            b,c=sorted((3,4),key=lambda i:len(cols[i]))
            S=[0]*5
            for u,v in product(cols[x],cols[y]):
                r=(-1-u-v)%L
                if r not in cols[z]:continue
                S[x],S[y],S[z]=u,v,r
                for t in cols[b]:
                    d=(S[2]-S[1]-t)%L
                    if d not in cols[c]:continue
                    S[b],S[c]=t,d
                    for T in product(*(a[e] for a,e in zip(cols,S))):
                        new.add(T)
        old,H,prior=n,G,L
        rows=new
        terms.cache_clear()
        sizes.append(len(rows))
    print(q,j,r0,'counts',sizes,flush=True)
    assert tuple(sizes)==counts[q,j,r0]
    return H,rows

def bound(T,H,q,j,r0):
    # At least one term has exact exponents and omits a packet prime.
    terms=[]
    for z in T:
        if not all(x<h for x,h in zip(z,H)):continue
        d=prod(p**v for p,v in zip((2,3,r0,7,q),z))
        for p,r in ((7,1),(q,j)):
            if d%p==0:continue
            k=(p-1)//r
            terms.append(Fraction((r*d)**k,r*p**(k-2)))
    assert terms
    return min(terms)

def threshold(q,j,r=5):
    return 1<<exponents[q,j,r]

def verify():
    import os
    checks=["-fsanitize=undefined","-fno-sanitize-recover=all"] if os.getenv("RANK_SANITIZE") else []
    if not __debug__:raise RuntimeError('Enable assertions')
    assert 2925**6 < 7**4*2**59
    assert 891**4 < 25*2**35
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp).resolve()/'signed'
        src=Path(__file__).with_suffix('.cpp').resolve()
        subprocess.run(['g++','-std=c++17','-O3',*checks,str(src),'-o',str(exe)],check=True)
        for q,j,r in counts:
            H,rows=lift(q,j,r,initial(exe,q,j,r))
            D=max(bound(T,H,q,j,r) for T in rows)
            assert D<threshold(q,j,r)
            print('absolute upper bound',D)
if __name__=='__main__':verify()
