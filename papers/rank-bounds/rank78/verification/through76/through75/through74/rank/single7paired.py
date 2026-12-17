"""Finite simultaneous exponent lifting for the isolated 5 and 7 test.

Each listed exponent is exact below the indicated threshold.  At
or above the threshold it represents the infinitely many exponents
in its progression with step n.  The repeated exponent has lower
endpoint three at every stage, so equality can be imposed verbatim.
"""
from itertools import product
from math import gcd,prod
from collections import defaultdict
from functools import cache
SPEC={36:(4,3,1,1),180:(4,3,2,1),1260:(4,3,2,2),8820:(4,3,2,3)}
BASE=(2,3,5,7)
def modulus(n):
    L=prod(p**a for p,a in zip(BASE,SPEC[n]))*gcd(*(p**n-1 for p in BASE))
    assert all(pow(p,a+n,L)==pow(p,a,L) for p,a in zip(BASE,SPEC[n]))
    return L
def model(p):
    q=35//p
    lists=((q,p),(3,p),(3,q),(2,q,p),(2,3,p),(2,3,q))
    return q,lists
def first(p):
    n=36; L=modulus(n)
    q,lists=model(p)
    tables=[]
    for i,P in enumerate(lists):
        U=[]
        for r in P:
            if i<2 and r==p: U.append(range(3,38,2))
            else:U.append(range(3 if i==2 and r==3 else 1,n+SPEC[n][BASE.index(r)]))
        D=defaultdict(list)
        for V in product((-1,1),*U):
            z=V[0]*prod(x**y for x,y in zip(P,V[1:]))%L
            if (1+z)%(3,q,p)[i%3]==0:D[z].append(V)
        tables.append(D)
    A,B,C,E,F,G=tables
    odd=[];four=[]
    for a,b in product(A,B):
        v=[(X,Y) for X,Y in product(A[a],B[b]) if X[-1]==Y[-1]]
        if not v:continue
        c=(-1-a-b)%L
        if c in C:
            for (X,Y),Z in product(v,C[c]):
                if X[0]+Y[0]+Z[0]==-1:odd.append((X,Y,Z))
        for c in C:
            d=-(1+a+b+c)//2
            for h in d,d+L//2:
                e,f,g=(a+h)%L,(b+h)%L,(c+h)%L
                if e not in E or f not in F or g not in G:continue
                for (X,Y),Z,T,U,V in product(v,C[c],E[e],F[f],G[g]):
                    four.append((X,Y,Z,T,U,V))
    return odd,four
def lift(p,rows,m,n):
    q,lists=model(p)
    L=modulus(n)
    assert L%modulus(m)==0
    @cache
    def elements(i,T):
        D=defaultdict(list)
        bounds=[]
        for r,j in zip(lists[i],T[1:]):
            a=BASE.index(r)
            bounds.append((j,) if j<SPEC[m][a] else range(j,max(SPEC[n][a],3 if r==p and i<2 else 1)+n,m))
        for V in product(*bounds):
            z=T[0]*prod(pow(r,v,L) for r,v in zip(lists[i],V))%L
            if i==2 and any(v<SPEC[n][BASE.index(r)] and 2*r**v<=p*p for r,v in zip(lists[i],V)):continue
            D[z].append((T[0],*V))
        return D
    out=set()
    for row in rows:
        A,B,C,*rest=[elements(i,T) for i,T in enumerate(row)]
        if rest:E,F,G=rest
        for a,b in product(A,B):
            v=[(X,Y) for X,Y in product(A[a],B[b]) if X[-1]==Y[-1]]
            if not v:continue
            if not rest:
                c=(-1-a-b)%L
                if c in C:
                    for (X,Y),Z in product(v,C[c]):
                        out.add((X,Y,Z))
                continue
            for c in C:
                d=-(1+a+b+c)//2
                for h in d,d+L//2:
                    e,f,g=(a+h)%L,(b+h)%L,(c+h)%L
                    if e not in E or f not in F or g not in G:continue
                    for (X,Y),Z,T,U,V in product(v,C[c],E[e],F[f],G[g]):
                        out.add((X,Y,Z,T,U,V))
    return sorted(out)
def verify():
    result = {}
    for p in (7,5):
        odd,four=first(p)
        counts=[(len(odd),len(four))]
        for m,n in zip(SPEC,list(SPEC)[1:]):
            odd=lift(p,odd,m,n)
            four=lift(p,four,m,n)
            counts.append((len(odd),len(four)))
            if not odd and not four:
                break
        result[p]=counts
    assert result == {7:[(18,726),(1,2),(1,0),(0,0)],
                      5:[(5,290),(1,0),(0,0)]},result
    print("Sparse short triples",result)

if __name__=='__main__':
    verify()
