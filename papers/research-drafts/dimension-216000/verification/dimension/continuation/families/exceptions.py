"""Exceptional fresh odd primes after divisor descent.
Emit a necessary list, not witnesses. All exponents of the extra prime
are admitted together. Never scan any larger dimension.
"""
from functools import lru_cache
from math import prod
from collections import Counter
import gzip,sys,bisect
from fresh import R,prime,tests,bound
from swaprules import impossible
from rays import INF,one,three,parse,ROOT,gap,cert


def raw(A,T):
    if len(A)<2 or T<3:return
    S=dict(A)
    Q=sorted(tests(A))
    for p in primes[:bisect.bisect_right(primes,T)]:
        if p in S:continue
        if len(A)==3 and tuple(S)[:2]==(2,3) and S[2]<=9 and S[3]<=4 and A[-1][1]<=4 and (p not in R(2**(S[2]//2)) or impossible(p,A[-1][0])):continue
        if any(gap(p,t,e,C,d) for u,t,e,C,d in Q):continue
        B=tuple(sorted(A+((p,INF),)))
        if len(B)==3:
            if three(B):continue
        elif one(B,False) and one(B,True):
            continue
        yield p


def verify(write):
    known={}
    free=Counter()
    if write:
        dst=gzip.GzipFile("exceptions.tsv.gz","wb",mtime=0)
        dst.write(b'M\tpossible_odd_primes\n')
    with gzip.open(ROOT/'ledger.tsv.gz','rt') as f, gzip.open(ROOT/'fresh.tsv.gz','rt') as g:
        next(f);next(g)
        for i,line in enumerate(f,1):
            n,s,*_=line.split('\t')
            N,v=map(int,next(g).split())
            assert N==int(n)
            assert 0<=v<=26083
            A=parse(s)
            if not v:B=()
            else:
                C=set(raw(A,bound(A)))
                for p,e in A:C.update(known.get(N//(p if e>2 else p*p),()))
                C.difference_update(dict(A))
                B=tuple(sorted(C))
                assert max(B,default=0)<=v
            if B:known[N]=B
            free[len(A),bool(B)]+=1
            if write:dst.write(f'{N}\t{" ".join(map(str,B))}\n'.encode())
            if '--verbose' in sys.argv and i%25000==0:
                print(i,len(known),one.cache_info(),file=sys.stderr,flush=True)
            if N in (176400**2,5*88200**2,12*54000**2,15*54000**2):
                print(N,'exceptions',len(B),'max',max(B,default=0))
        assert i==464062 and g.readline()==''
    if write:dst.close()
    print("Support size, no exceptions, exceptions")
    for k in range(7):print(k,free[k,False],free[k,True])
    print("Admit all",i-len(known),"max",max(map(max,known.values())))
    print("Total necessary list size",sum(map(len,known.values())))


primes=[p for p in range(3,26084,2) if prime(p)]
if __name__=='__main__':
    verify('--write' in sys.argv)
