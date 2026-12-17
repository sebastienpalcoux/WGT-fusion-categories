"""Four prime support 2,3,7,q with packets at 7 and q."""
from itertools import product
from more import period
from pairs import exponent_pairs

def test(q,n=60):
    L=period(n)
    assert L%(16*27*7*q)==0
    P=(3,7,q)
    K=7*q
    signs=(-1,1)
    for a,b,c in product(signs,repeat=3):
        for u,v in product(range(2,10),repeat=2):
            assert (1+K)**2<3**10
            assert 1+a*K+b*q*3**u+c*7*3**v
    odd={3:[s*K%L for s in signs if (1+s*K)%3==0]}
    even={3:{s*K*2**i%L for s in signs for i,b in exponent_pairs(n,1,0)}}
    for p in (7,q):
        k=K//p
        odd[p]={s*k*3**b%L for b,s in product(range(2,n+3),signs) if (1+s*k*3**b)%p==0}
        even[p]={s*k*2**i*3**b%L for (i,b),s in product(exponent_pairs(n,1),signs) if b and (1+s*k*2**i*3**b)%p==0}
    out=set()
    for A,B,C in product(*[odd[r]for r in P]):
        D=(A,B,C)
        h=-(1+A+B+C)//2
        for l in (h,h+L//2):
            E=tuple((x+l)%L for x in D)
            U=[p for p,e in zip(P,E)if e in even[p]]
            if len(U)>=2:
                out.add((D,E,tuple(U)))
    assert not out
    print("Two packets at 7 and",q,"signed triples 0, paired patterns 0")

def verify():
    for q in (11,13):
        test(q)

if __name__=='__main__':
    verify()
