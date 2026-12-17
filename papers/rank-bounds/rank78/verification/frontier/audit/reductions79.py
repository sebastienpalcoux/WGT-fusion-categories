"""Additional cross-checks of the finite rank calculations, limited to R=78.

From verification/frontier/audit, run python3 reductions79.py ../rank
Recompute the two weight bounds by costs, residue feasibility by local
coordinates, and the p-adic lifts by complete residues at each precision.
Each is compared to the driver at every call in census.jobs().
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import prod
from pathlib import Path
from hashlib import sha256
import sys
assert __debug__ and len(sys.argv)==2
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
import census
assert census.RANK==78
R=78
budget0,restr0,finite0,pure0=census.budget,census.restrictions,census.finite_lifts,census.pure_bound
calls=Counter()

@cache
def w(d):
    return Q(1,d*d)

@cache
def c(b,d):
    return w(b)-w(d)

def budget(s,F,J,m,dense):
    k=len(s)
    assert m in (0,1,2,3,4,5,6,8)
    if k==4 and J and max(J)>=2*min(J):
        return False
    fixed=m*w(4)+sum(Q(j,p) for p,j in J.items())
    if fixed>=1:
        return False
    incidence=Counter(p for f in F for p in f)
    M=prod(s)*prod(p for p in s if p not in J and (p<5 or not incidence[p] or k==3))
    P=[p for p in s[1:] if p not in J and not incidence[p]]
    fixed+=w(M)+sum((p-1)*(p if p in dense else 1)*w(p*p) for p in P)
    left=R-1-m-sum(p*j for p,j in J.items())-sum((p-1)*(p if p in dense else 1) for p in P)
    if left<0:
        return False
    base=6 if any({2,3}<=set(f) for f in F) else 8
    room=[left,left]
    excess=[fixed+left*w(base)-1,fixed+left*w(8)-1]
    def charge(i,n,d):
        room[i]-=n
        excess[i]-=n*c(8 if i else base,d)
    if m==6 and s==(2,3,5,7) and J=={7:1}:
        charge(1,7,280)
    elif m==8 and k==6:
        charge(1,4,20)
        charge(1,2,40)
        isolated={p for p in s[1:] if p>3 and not incidence[p] and p not in dense}
        if len(isolated)>=4:
            if isolated<=set(J):
                return False
            q=min(isolated-set(J))
            charge(1,q-1,q*q)
    elif m==8:
        charge(1,4,20)
    elif m==6 and k<=5:
        charge(1,3,24)
        charge(1,3,40)
    elif m==4 or (k==4 and m in (2,3)):
        charge(1,3,20)
    elif m>=5:
        charge(1,5 if k==6 and m==6 else 2,20)
    both=[p for p in s if p>3 and incidence[p]==2 and (2,p) in F and (3,p) in F]
    for p in both:
        excess[1]-=2*(p-1)*sum(c(8,p*d) for d in (2,3,6))
    for f in F:
        d=prod(f)
        n=d-1
        t=d-prod(p for p in f if p<=3)
        if len(f)==2 and incidence[f[1]]==1 and f[0]<5:
            n=f[0]**2*(f[1]-1)
            if f[1]>=5:
                t=n
        charge(0,n,d)
        if not set(f).intersection(both):
            charge(1,t,d)
    if min(excess)<0 or min(room)<0:
        return False
    required=Counter()
    def reserve(local):
        for i,value in enumerate(sorted(local,reverse=True)):
            required[i]=max(required[i],value)
    if not J and any(incidence[p]==0 for p in s):
        reserve([base]*3)
    for p,j in J.items():
        d=4*p if p==5 else 2*p
        n=4 if p==5 or j>1 else 3
        if k==4:
            reserve([max(p*q,d) for q in s if p!=q]+[d]*(n-3))
        else:
            reserve([d]*n)
    if k==4:
        reserve({p*q for p in J for q in s if p!=q})
    for d in required.values():
        charge(0,1,d)
    return min(room)>=0 and min(excess)>=0

def compare_budget(*args):
    expected=budget0(*args)
    assert expected==budget(*args),args
    calls['weight tests',expected]+=1
    return expected

def mul(x,y,P):
    return tuple(u*v%p for u,v,p in zip(x,y,P))

@cache
def group(P,params):
    # Retain coordinatewise minima among exponents with a given product.
    # Later congruences depend only on that product.
    if not params:
        return {(1,)*len(P):()}
    p,lo,step=params[-1]
    rest=group(P,params[:-1])
    power={}
    r=lo
    while True:
        a=tuple(pow(p,r,q) if q!=p else 1 for q in P)
        if a in power:
            assert power[a]==lo
            break
        power[a]=r
        r+=step
    result={}
    for a,minimum in rest.items():
        for b,e in power.items():
            z=mul(a,b,P)
            trial=minimum+(e,)
            result[z]=trial if z not in result else tuple(map(min,result[z],trial))
    return result

def restrictions(s,F,J,m,dense,sparse):
    k=len(s)
    P=tuple(sorted(set(J)|(sparse if k<6 else set())))
    used={p for f in F for p in f}
    params=[]
    for p in s:
        lo=2 if p<5 or k==3 or p not in used or (m and k==4 and any({2,p}<=set(f) for f in F)) else 1
        if p in sparse or (p==2 and m>=5):
            lo=3
        params.append((p,1 if p in J else lo,0 if p in J else 2 if p in sparse else 1))
    if not P:
        return [lo for p,lo,t in params],[1]*k
    base=1+m+3+sum(prod(f)-1 for f in F)+sum(p*j for p,j in J.items())
    base+=sum((p-1)*(p if p in dense else 1) for p in s[1:] if p not in J and p not in used)
    if base>R:
        return None
    minimum=None
    for power,exps in group(P,tuple(params)).items():
        for sign in (1,-1):
            lam={p:sign*pow(u,-1,p)%p for p,u in zip(P,power)}
            if any(lam[p]!=j for p,j in J.items()):
                continue
            if base+sum((p-1)*(lam.get(p,1)-1) for p in sparse)>R:
                continue
            digits=tuple(lam.get(p,1) for p in s)
            row=exps+digits
            if minimum is None:
                minimum=row
            else:
                minimum=tuple(map(min,minimum,row))
    return None if minimum is None else (list(minimum[:k]),list(minimum[k:]))

def compare_restrictions(*args):
    expected=restr0(*args)
    test=restrictions(*args)
    assert expected==test,(args,expected,test)
    calls['local residue tests',bool(test)]+=1
    return expected

@cache
def compare_lifts(packets,p):
    found=[]
    for a,b in product(range(2,17),range(2,11)):
        N=2**a*3**b*prod(q for q,j in packets)
        for sign in (1,-1):
            d=3 if p else 0
            while True:
                M=N*(p**d)
                cost=0
                residue=(-sign*pow(N,-1,p**d))%(p**d) if p else 0
                q=pow(p,d-1) if p else 1
                x=residue%q
                while x:
                    x,r=divmod(x,p**2)
                    cost+=r
                if p and cost>=p:
                    break
                if residue<q and all((M//t*j+sign)%t==0 for t,j in packets):
                    found.append((a,b,d,cost))
                if not p:
                    break
                d+=2
    expected=finite0(packets,p)
    assert sorted(found)==sorted(expected),(packets,p)
    calls['lift tables',True]+=1
    calls['finite lifts',True]+=len(found)
    return expected

caps=Counter()
def pure_bound(row):
    r,m,k=row[:3]
    s=row[3:3+k]
    t=4+k
    edges=row[t:t+row[t-1]]
    t+=len(edges)
    packet=dict(zip(s,row[t:t+k]))
    dense=row[t+k]
    low,h=row[t+k+1:t+2*k+1],dict(zip(s,row[t+2*k+1:-1]))
    sparse=[p for p in s if p>=5 and not packet[p] and (dense*prod(edges))%p]
    if not sparse:
        return True
    E=R*w(8)-1-c(8,prod(p**min(x,3) for p,x in zip(s,low)))
    vacant=R-1
    def cost(n,b):
        nonlocal vacant,E
        vacant-=n
        E-=n*c(8,b)
    cost(m,4)
    if m==6:
        if k<=5:
            cost(3,24)
            cost(3,40)
        else:
            cost(3,20)
            cost(2,40)
    if m==4:
        cost(3,20)
    if m==8:
        cost(4,20)
    for p in s:
        cost(p*packet[p],p)
        if dense%p==0:
            cost(p*(p-1),p*p)
        if p in sparse:
            cost((p-1)*h[p]+1,p*p)
    if vacant<0 or E<0:
        return False
    for p in sparse:
        shortfall=Q(p+1,p*p-2)
        N=0
        while N*w(p)<1-shortfall:
            N+=1
        assert vacant<N-1 or E+c(8,p*p)<N*c(8,p**3)
        if k==5 and 3 in s:
            extra=max(n for n in range(vacant+1) if n*c(8,p*p)<=E)
            cap=(p-1)*h[p]+1+extra
            if cap>p*p-3:
                z=census.late79.Profile(row)
                assert p==5 and z.S==(2,3,5,7,11) and z.J=={7:2,11:1}
                assert census.late79.theorem(z) in ('mixtriple77','three5')
            caps[p]=max(caps[p],cap)
    return True

def compare_pure(row):
    expected=pure0(row)
    assert expected==pure_bound(row),row
    calls['pure counts',expected]+=1
    return expected

census.budget=compare_budget
census.restrictions=compare_restrictions
census.finite_lifts=compare_lifts
census.pure_bound=compare_pure
rows=list(census.jobs())
assert caps==census.pure_caps
print("Preliminary hash",sha256(''.join(f'{i} {row}\n' for i,row in enumerate(rows)).encode()).hexdigest())
print('All arithmetic comparisons passed.')
for label in sorted({name for name,ok in calls}):
    print(label,'retained',calls[label,True],'rejected',calls[label,False])
print('Pure count caps',sorted(caps.items()))
print('Preliminary profiles',len(rows))
