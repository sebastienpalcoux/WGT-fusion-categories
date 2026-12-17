"""Independent check of single sparse primes 5 and 11, m=6."""
from math import prod
from itertools import product

def modulus(n,L,T):
    for p,a in T.items():
        assert L%p==0 and pow(p,n+a,L)==pow(p,a,L)
    print('Period',n,'modulus',L,'thresholds',T)

def signed(u,p):
    if u%p==1:return -u
    if u%p==p-1:return u

def verify():
    T,L={2:4,3:2,5:2,11:1},6814407600
    modulus(60,L,T)
    evens={}
    for p in (3,5,11):
        e=set()
        bases=[q for q in T if q!=p]
        for vals in product(*(range(1,T[q]+60) for q in bases)):
            value=prod(pow(q,a,L) for q,a in zip(bases,vals))%L
            d=signed(value,p)
            if d is not None:e.add(d%L)
        evens[p]=e
        print('Omitting',p,'signed even residues',len(e))
    triples=set();matched=0
    for a,b in product(range(3,63,2),repeat=2):
        X=signed(pow(5,a,L)*pow(11,b,L)%L,3)
        odds5=[(u,signed(pow(3,u,L)*pow(11,b,L)%L,5)) for u in range(3,63)]
        odds11=[(v,signed(pow(3,v,L)*pow(5,a,L)%L,11)) for v in range(3,63)]
        for (u,Y),(v,Z) in product(odds5,odds11):
            if Y is None or Z is None:continue
            total=1+X+Y+Z
            if total%L==0:triples.add((a,b,u,v,X>0,Y>0,Z>0))
            assert total%2==0
            shift=(-total//2)%L
            for h in (shift,(shift+L//2)%L):
                if (X+h)%L in evens[3] and (Y+h)%L in evens[5] and (Z+h)%L in evens[11]:
                    matched+=1
    print('Complete six-hit matches',matched,'odd triples',sorted(triples))
    assert matched==0 and triples=={(61,61,62,62,False,True,False)}
    U,M={2:4,3:2,5:3,11:1},519632651538000
    modulus(300,M,U)
    assert M%L==0
    for e,f,r,s in product(range(5),repeat=4):
        a,b,u,v=61+60*e,61+60*f,62+60*r,62+60*s
        assert (1-5**a*11**b+3**u*11**b-3**v*5**a)%M
    print('Lifted combinations 625 survivors 0')

if __name__=='__main__':verify()
