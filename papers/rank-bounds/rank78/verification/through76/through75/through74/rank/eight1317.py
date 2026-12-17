"""Four sign patterns and complete packets at seven, thirteen, seventeen."""
from functools import cache
from math import gcd,prod
from eights import rows

def verify():
    P=(3,5,7,13,17)
    W=prod(P)
    @cache
    def group(m,even):
        n=W//m
        H={1%n}
        for b in (2,3,5):
            if (b==2 and even) or m%b==0:
                K=H.copy()
                for x in K:
                    y=x*b%n
                    while y not in H:
                        H.add(y)
                        y=y*b%n
        return H
    def allowed(x,even,s):
        m=gcd(x,W)
        return (s*x//m)%(W//m) in group(m,even)
    R=list(rows(P))
    total=0
    for X in R:
        if not any(all(allowed(x,False,s) for x in X[:3]) for s in (-1,1)):continue
        total+=1
        assert any(not any(allowed(x,True,s) for s in (-1,1)) for x in X[3:])
    print("Eight fours, packets 7,13,17   profiles",len(R),"odd",total,"survivors 0")

if __name__=="__main__":
    verify()
