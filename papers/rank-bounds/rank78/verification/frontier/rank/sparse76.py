"""Sparse powers at rank 75, m=6. All inequalities use rationals."""
from fractions import Fraction as F
from math import prod
from itertools import product
from collections import defaultdict

def runs(v,p,limit,minimum=1):
    # v = signed product of other prime powers, C v = 1 mod P
    u=pow(v,-1,p*p)
    a=2
    r=1
    digits=[]
    while True:
        c=r*u%(p*p)
        if c>limit: return
        digits.append(c)
        assert (r-c*v)%(p*p)==0
        r=(r-c*v)//(p*p)
        assert r
        if r%p==0 and sum(digits)>=minimum:
            yield a,tuple(digits)
        a+=1
        limit-=c

def few(p, limit, minimum, q, j, low=(3,2), high=(90,90)):
    K=prod(j)
    assert 1<=minimum<=limit<p
    def valid(v):
        return all(i*v//u%u==1 for u,i in j.items())
    if q:
        top=((limit+1)*K*2**(high[0]-1)*3**(high[1]-1)+1)**limit
        def listed(x,m,c):
            z=x**3
            i=2
            candidates=defaultdict(list)
            while z<=top:
                for y in range(1,c+1):
                    candidates[pow(z*y,-1,m)].append((z,i))
                z*=x*x
                i+=1
            return candidates
        Ps=listed(p,q**3,1)
        Qs=listed(q,p*p,limit)
    for a,b,sign in product(range(low[0],high[0]), range(low[1],high[1]), (1,-1)):
        v=sign*K*2**a*3**b
        if not q:
            for i,d in runs(v,p,limit,minimum):
                if valid(v*p**(2*i-1)): yield (a,b,sign,i,d,None)
            continue
        bound=((limit+1)*abs(v)+1)**limit
        # P < Q
        for P,i in Ps.get(v%q**3,()):
            if P>bound:break
            W=v*P
            for t,E in runs(W,q,1):
                Q=q**(2*t-1)
                if Q<P or not valid(W*Q): continue
                for k,d in runs(v*Q,p,limit,minimum):
                    if k==i: yield (a,b,sign,i,d,t)
        for Q,t in Qs.get(v%(p*p),()):
            if Q>bound:break
            W=v*Q
            for i,d in runs(W,p,limit,minimum):
                P=p**(2*i-1)
                if P<Q or not valid(W*P) or (v*P-1)%Q:continue
                yield (a,b,sign,i,d,t)

cases={
637:(5,3,2,11,{7:1}),657:(5,3,2,11,{7:2}),
699:(7,2,2,None,{5:1,11:2}),
871:(5,2,1,13,{7:1}),880:(5,4,2,None,{7:1,13:1}),
891:(5,2,1,13,{7:2}),915:(7,2,2,13,{5:1}),
1092:(5,2,1,None,{7:1,17:1}),1103:(5,2,1,None,{7:2,17:1}),
1108:(7,1,1,17,{5:1}),1377:(11,1,1,13,{5:1}),
1631:(11,1,1,None,{7:2,13:1}),
1923:(5,2,2,None,{7:1,11:1,13:1}),1930:(5,1,1,13,{7:2,11:1}),
1950:(7,1,1,13,{5:1,11:1}),
1980:(11,2,2,None,{5:1,7:1,13:1}),
2029:(11,2,2,None,{5:1,7:2,13:1}),
2122:(11,1,1,17,{5:1,7:2}),
2157:(7,1,1,None,{5:1,11:1,17:1}),
2165:(11,1,1,17,{5:1,7:1}),
2267:(11,1,1,19,{5:1,7:2}),
2375:(13,1,1,17,{5:1,7:2})}

def cutoff(id):
    return {699:58,880:50,1092:29,1103:44}.get(id,60),36

def split(x):
    if x.m!=6 or x.S[:2]!=(2,3) or x.dense!=1 or x.edges!={6} or x.exact:
        return None
    for ident,(p,A,minimum,q,J) in cases.items():
        if x.J!=J or x.sparse!=({p,q} if q else {p}):
            continue
        if x.digit[x.S.index(p)]!=minimum or (q and x.digit[x.S.index(q)]!=1):
            continue
        if ident in (871,891):
            # sq:pairsfast76
            def candidate(a,b):
                low=list(x.low)
                minimum=(a,b,3,1,3) if ident==871 else (a,b,9,1,7)
                low=[max(l,m) for l,m in zip(low,minimum)]
                return (*x.row[:x.start],*low,*x.row[x.start+5:])
            return tuple(dict.fromkeys((candidate(112,2),candidate(4,112))))
        alpha,beta=cutoff(ident)
        if x.low[0]>=alpha or x.low[1]>=beta:
            return None
        start=x.start
        return ((*x.row[:start],alpha,*x.row[start+1:]),
                (*x.row[:start+1],beta,*x.row[start+2:]))

def verify():
    w=F(1,64)
    def c(b):
        return w-F(1,b*b)
    for ident,(p,A,f,q,J) in cases.items():
        alpha,beta=cutoff(ident)
        R=F(1,10**8)+F(6,16)+sum(F(h,r) for r,h in J.items())
        R+=(68-sum(h*r for r,h in J.items()))*w-1-F(8999,10**5)
        if J.get(7)==2:
            R-=2*c(42)
        if J.get(11)==2:
            R-=2*c(110)
        if ident==1108:
            R-=2*c(9)
        assert R<((p-1)*(A+1)+1)*c(p*p)+(q*c(q*q) if q else 0)
        if q:
            assert R<((p-1)*f+1)*c(p*p)+(2*q-1)*c(q*q)
        # Whenever the only digit is one, the short-run lemma applies.
        for u in ([q] if q else [])+([p] if A==1 else []):
            other=(q*c(q*q) if q and u==p else ((p-1)*f+1)*c(p*p) if q else 0)
            assert R-other < (u*u-2)*c(u*u)
        survivors=list(few(p,A,f,q,J,high=(alpha,beta)))
        assert not survivors, (ident,survivors)
        print(ident, p, q, J, (f,A), (alpha,beta), len(survivors))


if __name__ == "__main__":
    verify()
