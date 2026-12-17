"""One label per primitive phase at five, with packet seven."""
from itertools import product
from math import gcd
from collections import defaultdict

def verify():
    n=180
    L=16*27*25*gcd(2**n-1,3**n-1,5**n-1)
    assert L%(16*27*5*7)==0
    assert all((q**(b+n)-q**b)%L==0 for q,b in ((2,4),(3,3),(5,2)))
    E=defaultdict(list)
    for i,w,s in product(range(1,n+4),range(1,n+3),(-1,1)):
        E[s*2**(i+1)*3**w*7%L].append((s,i,w))
    threes=[(s*3**b,b,s)for b,s in product(range(1,n+3),(-1,1))]
    out=[]
    for a in range(2,n+3):
        P=5**(2*a-1)
        C=[(z*7*5**(a-1)%L,v,t) for z,v,t in threes]
        for y,u,s in threes:
            if (y*P+1)%7 or u<2:continue
            H=-(1+7*P+y*P)%L
            for x,v,t in C:
                hit=E.get((H-x)%L)
                if hit:
                    for row in hit:
                        out.append((a,s,u,t,v,*row))
    assert len(E)==66248
    assert sorted(out)==[(2,-1,3,1,4,-1,i,1) for i in (3,183)]
    assert pow(3,n,25)==1
    for a,s,u,t,v,h,i,w in out:
        P=5**(2*a-1)
        r=(t*3**v*7*5**(a-1)+P//2)%P-P//2
        assert r==-40 and r*r>P+P//5-1
    print("Single 5 with packet 7",n,len(E),"before final test",len(out),"survivors",0)

if __name__=='__main__':
    verify()
