"""Ordinary seven-packet on support 2357, independently of the number of fours."""
from collections import defaultdict
from itertools import product
from seven3shape import modulus,centered

def first():
    m=modulus(36,1)
    def terms(p,q,I,J):
        out=defaultdict(list)
        for i,j in product(I,J):
            w=p**i*q**j
            k=centered(-w,7)
            if 1<=abs(k)<=2:
                out[k*w%m].append((k,i,j))
        return out
    I=range(2,40)
    J=range(2,39)
    K=range(1,37)
    X=terms(3,5,J,K)
    Y=terms(2,5,I,K)
    Z=terms(2,3,I,J)
    rows=set()
    for x,y in product(X,Y):
        for row in product(X[x],Y[y],Z.get((1-x-y)%m,())):
            if sum(t[0]**2 for t in row)==6:
                rows.add(row)
    return rows

def lift(rows,n,v):
    t=5*n
    m=modulus(t,v+1)
    assert m%modulus(n,v)==0
    def reps(p,a):
        threshold={2:4,3:3,5:v}[p]
        if a<threshold:return (a,)
        return range(a,t+threshold+(p==5),n)
    def terms(A,p,q):
        k,i,j=A
        out=defaultdict(list)
        for a,b in product(reps(p,i),reps(q,j)):
            w=pow(p,a,m)*pow(q,b,m)%m
            assert k==centered(-w,7)
            out[k*w%m].append((k,a,b))
        return out
    out=set()
    for A,B,C in rows:
        X=terms(A,3,5)
        Y=terms(B,2,5)
        Z=terms(C,2,3)
        for x,y in product(X,Y):
            out.update(product(X[x],Y[y],Z.get((1-x-y)%m,())))
    return out

def verify():
    rows=first()
    sizes=[len(rows)]
    for n,v in [(36,1),(180,2),(900,3)]:
        rows=lift(rows,n,v)
        sizes.append(len(rows))
    assert sizes==[60,2,1,1]
    assert rows=={((-1,4499,5),(1,3,3),(2,6,4499))}
    assert (2**3*5**3-1)%81
    print("Ordinary seven packet on 2357   three-term lifts",sizes,"   solutions 0")
if __name__=="__main__":verify()
