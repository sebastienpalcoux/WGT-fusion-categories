"""Signed odd degrees and the valuation-one minimum check."""

from collections import Counter
from itertools import combinations_with_replacement, permutations, product
from math import gcd

m=11025
P=(3,5,7)
all_odd=[a for a in range(3,m+1,2) if m%a==0]
D=[a for a in all_odd if sum(a%p==0 for p in P)>=2]
signed=sorted(D+[-a for a in D])
tests=[(3,35,(5,7,25,49)),
       (5,315,(3,7,9,15,35,45,49,245)),
       (7,1575,(3,5,9,21,25,35,63,175))]


def principal():
    for tail in combinations_with_replacement(signed,3):
        if any(sum(abs(x)==d for x in tail)==1 for d in (15,75)):
            continue
        x=(1,)+tail
        s=sum(x)
        if s%16:
            continue
        for h in D:
            if s%(16*h):
                continue
            if any(h%p==0 and all(j%p==0 for j in tail) for p in P):
                continue
            yield x,h


def mixed(p,M,hs):
    for x in combinations_with_replacement(signed,4):
        s=sum(x)
        if s%16:
            continue
        for h in hs:
            if s%(16*h) or h%gcd(*x) or (s-8*h)%M:
                continue
            if p!=3:
                # Transport at H on the possible P_p subsets of minima.
                possible=[j for j in x if j%(105//p)==0 and j%(p*p)]
                modulus=p*p if h%p==0 else p
                if not any((sum(j*a for j,a in zip(possible,b))-8*h)%modulus==0
                           for b in product((0,1),repeat=len(possible))):
                    continue
            yield x,h


def moving(x):
    for v in sorted(set(x)):
        if x.count(v)>=2:
            t=list(x)
            t.remove(v)
            t.remove(v)
            yield t[0],v,v,t[1]


def output(name,entries):
    a=b=0
    def emit(f,x,h):
        t=[(x[0]+v)//2-sum(x)//4 for v in x[1:]]
        print(*x,*t,h,file=f)
    with open('fixed-'+name+'.degrees','w') as f,open('moving-'+name+'.degrees','w') as g:
        for x,h in entries:
            emit(f,x,h)
            a+=1
            for y in moving(x):
                emit(g,y,h)
                b+=1
    print(name,'degree lists',a,b,flush=True)
    return a,b


def transport(d,K,p):
    def power(x):
        return p*p if x%(p*p)==0 else p if x%p==0 else 1
    q=[power(x) for x in d]
    choices=[i for i,x in enumerate(d) if i!=4 and
             ((x%3!=0) if p==3 else
              (q[i]!=p*p and (x%4==0 or x%(105//p)==0)))]
    for b in product((0,1),repeat=len(choices)):
        I=(4,)+tuple(i for i,f in zip(choices,b) if f)
        y=[sum(row[i]*d[i] for i in I) for row in K]
        if any(v%u for v,u in zip(y,q)):
            continue
        lam=y[4]*pow(8*d[4],-1,p)%p if p==3 else 1
        if all((y[i]-8*lam*d[i])%(p*q[i])==0 for i in I):
            yield I


W=((1,1,1,1),(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1))


def had(x):
    a,b,c,d=x
    return a+b+c+d,a+b-c-d,a-b+c-d,a-b-c+d


def minimum_one(hs,M):
    involutions=[s for s in permutations(range(4))
                 if all(s[s[i]]==i for i in range(4))]
    for base in combinations_with_replacement(signed,4):
        S=sum(base)
        eligible=[h for h in hs if S%(8*h)==0 and (S-4*h)%M==0
                  and h%gcd(*base)==0]
        if not eligible:
            continue
        for h,t in product(eligible,(-1,1)):
            b=S//4-t*h
            if any((a-b)%4 for a in base):
                continue
            for s in involutions:
                if all((base[j]-b)%(4*base[i])==0 for i,j in enumerate(s)):
                    K=[tuple(2*t*(4*(j==s[i])-1) for j in range(4))+(4,)
                       for i in range(4)]+[(4,4,4,4,0)]
                    yield base,(h,),K
        a,b,c,d=base
        for x in (base,(a,b,d,c),(a,c,d,b)):
            q,y,w,z=had(x)
            if y%8 or w%8 or z%4:
                continue
            def extra(t):
                return [v for u in all_odd if t%(8*u)==0
                        for v in (u,-u) if (t-4*v)%M==0]
            for h,i,j,t in product(eligible,extra(y),extra(w),(-1,1)):
                v=had((h,i,j,t*z//4))
                if not all(r%(4*a)==0 for r,a in zip(v,x)):
                    continue
                K=[tuple(2*t*r[3]*s[3] for s in W)+tuple(4*b for b in r[:3])
                   for r in W]+[tuple(4*b for b in r)+(0,0,0) for r in W[:3]]
                yield x,(h,i,j),K


def check_one(p,M,hs):
    before=after=0
    for x,h,K in minimum_one(hs,M):
        d=tuple(2*i for i in x)+tuple(4*i for i in h)
        before+=1
        if any((sum(u*v for u,v in zip(row,d))-8*r)%M for row,r in zip(K,d)):
            continue
        after+=sum(1 for _ in transport(d,K,p))
    print(p,'minimum one',before,after,flush=True)
    assert after==0


if __name__=='__main__':
    assert output('principal',principal())==(83,1)
    for p,M,hs in tests:
        output(str(p),mixed(p,M,hs))
        check_one(p,M,hs)
