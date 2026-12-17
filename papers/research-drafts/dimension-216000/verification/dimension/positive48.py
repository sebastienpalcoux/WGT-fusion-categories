"""Nonzero displacement at three with a common degree 48."""
from collections import defaultdict
from math import gcd
import neutral48
from tern48 import subsets

def all_forms():
    saved=neutral48.T
    try:
        neutral48.T=sorted((x for x in range(-19600,19601)
                     if x%3==1 and abs(x)>=4 and 19600%x==0),key=abs)
        for name,r,f,a,t in neutral48.forms():
            h=tuple(y*t//x for x,y in zip(r,f))
            yield name,r,f,a,t,h
    finally:
        neutral48.T=saved

def key(row,i,q):
    *_,a,t,h=row
    return h[i]%q,tuple(sorted(y%q for y,k in zip(h,a)for _ in range(k)))

def common(row):
    name,r,f,a,t,h=row
    if 16 not in r or name=='D' or 40 in r: return
    for i,x in enumerate(r):
        if x!=16 or h[i]==-1:continue
        if name in ('W','F') and (r[0]!=16 or r[1]!=16 and r[-1]!=16):
            continue
        # f_X is a unit at 5,7.
        if gcd(t,35) in (5,7):
            yield i

def v2(x):
    return x&-x

def selected(row,q):
    name,r,f,a,t,h=row
    p=35//q
    if t%p or t%q==0:
        return
    # b gives the active row sums up to overall sign.
    b=tuple(1 if name=='D' else z//g for z,g in zip(a,f))
    for I in subsets(range(len(r))):
        if any(x%8==0 for x in r):continue
        if any(r[j]%p for j in I):continue
        if sum(a[j] for j in I) not in (2,3) or len(I)==len(r):continue
        if sum(a[j] for j in I)==3:
            yield I
            continue
        if any(h[j]%2 for j in I):continue
        w=sum(r[j]*b[j] for j in I)
        if w%v2(t):continue
        if any(w*f[j]%(v2(x)*(1+(j in I))) for j,x in enumerate(r)):continue
        yield I

def run():
    F=list(all_forms())
    for q in (7,5):
        p=35//q
        rec=defaultdict(set)
        for row in F:
            n,r,f,a,t,h=row
            for I in selected(row,q):
                m=sum(a[j] for j in I)
                for i in I:
                    rec[key(row,i,q),m].add((n,r,t,I))
        table=defaultdict(set)
        for row in F:
            n,r,f,a,t,h=row
            for i in common(row):
                if t%p: continue
                if n in ('R3','R4') and 4 in r:
                    if t==400: continue  # fixed-column argument
                    assert t==-80 and q==7
                    for nm,rr,t0,J in rec[key(row,i,q),3]:
                        assert (nm,rr,t0)==('R4',(-5,-20,25,100),100)
                        assert len({(t0//rr[j])%2 for j in J})>1
                A=rec[key(row,i,q),2]
                table[h[i],sum(a)].update(A)
                if A:
                    assert h[i]==(-10 if p==5 else 14)
                    assert n in ('W','F') and i==0
                    assert all(t0%(p*p)==0 for _,_,t0,_ in A)
        print('prime',q,'marker, total, count')
        for (h,s),A in sorted(table.items()):
            print(h,s,len(A))
            if A:
                print('  ',sorted(A))
if __name__=='__main__':run()
