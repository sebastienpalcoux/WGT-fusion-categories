"""Two complete packets at seven and seventeen with first power at five."""
from math import gcd
from itertools import combinations, combinations_with_replacement, product
from more import period
from pairs import centered, exponent_pairs


def verify():
    P = (7, 17)
    C = 5*7*17
    D = [c for c in range(1,C+1) if not C%c]
    L = period(48)
    assert L % (16*27*C) == 0
    for j in (1,2):
        J = (j,1)
        def legal(a,b,c):
            parts = (2**a, 3**b, gcd(c,5), gcd(c,7), gcd(c,17))
            if sum(x>1 for x in parts)<2:
                return False
            d = 2**a*3**b*c
            for p,i in zip(P,J):
                if d%p:
                    k = centered(-i*d,p)
                    if k%i or k*k>i*(p-i) or (i==1 and k*k>p-3):
                        return False
                    if 2*d<=p*max(parts):
                        return False
            return True
        odd=set()
        b=0
        while 3**b <= (1+C)**2:
            for c in D:
                if legal(0,b,c):
                    odd.update((3**b*c, -3**b*c))
            b+=1
        n=len(odd)
        for a,b in combinations_with_replacement(odd,2):
            c=-1-a-b
            if c in odd:
                assert min(gcd(a,b),gcd(a,c),gcd(b,c))==1

        odd,even=set(),set()
        for (a,b),c in product(exponent_pairs(48),D):
            if b and c==C:
                continue
            if legal(a,b,c):
                d = 2**a*3**b*c
                (even if a else odd).update((d%L,-d%L))
        first=[d for d in odd if d%7]
        second=[d for d in odd if d%17]
        assert not set(first).intersection(second)
        counts=n,len(odd),len(even),len(first),len(second)
        print("Mixed five, packets seven and seventeen, index",j,counts)
        parity = {x: sum((centered(-i*x,p)%2)<<t
                         for t,(p,i) in enumerate(zip(P,J))) for x in odd}
        goal = j%2+2
        thirds = [[x for x in odd if parity[x]==v] for v in range(4)]
        for a,b in product(first,second):
            if gcd(a,b,3*C)==1:
                continue
            for c in thirds[parity[a]^parity[b]^goal]:
                A=(a,b,c)
                if any(gcd(u,v,3*C)==1 for u,v in combinations(A,2)):
                    continue
                h=-(1+sum(A))//2
                for shift in (h,h+L//2):
                    if (a+shift)%L not in even:
                        continue
                    B=tuple((x+shift)%L for x in A)
                    if not all(y in even for y in B):
                        continue
                    if any(gcd(x,y,3*C)==1 for x,y in product(A,B)):
                        continue
                    assert any(sum(centered(-i*x,p)**2 for x in A+B)>i*(p-i)
                               for p,i in zip(P,J))

if __name__ == "__main__":
    verify()
