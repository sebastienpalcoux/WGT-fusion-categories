"""Extended sparse digit ranges at rank 74."""
from itertools import combinations
from runcrt74 import small

def verify():
    assert not list(small(5,{7:1,11:1},[(2,0),(3,0),(2,1)],42,33))
    assert not list(small(7,{5:1},[(2,0),(1,1),(1,2),(2,1)],25,25))
    for a in range(4,37):
        P=7**(2*a-1)
        T=min(P,7**7)
        for i,j in combinations(range(1,min(a-1,6)),2):
            D=5*(1+7**(2*i)+7**(2*j))
            for x in range(2,25):
                for y in range(2,25):
                    r=2**x*3**y
                    assert not any((r*D+s)%T==0 and (r*P+s)%5==0 for s in (-1,1))
    print("Sparse digit tests at rank 74   survivors 0")

if __name__=="__main__":
    verify()
