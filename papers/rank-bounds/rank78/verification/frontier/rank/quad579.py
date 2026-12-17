"""An exponent obstruction with sparse five and packet seven."""
from itertools import product, combinations_with_replacement

def exclusion(x):
    if (x.S==(2,3,5,7) and x.m==4 and x.J=={7:1}
        and x.sparse=={5} and x.low[1]>=11):
        return 'quad579'

def verify():
    assert (16*5**7)**5 < (3**56)*(7**5)
    cases=set()
    for a,b,g,j in product((2,3),range(2,56),(3,5,7),(1,2)):
        P=5**g
        terms=[0]+[5**i for i in range(0,g-2,2)]
        for u in combinations_with_replacement(terms,3):
            d=1+sum(u)
            z=(j*P+7*d)*2**a*3**b%(7*P)
            if z in (1,7*P-1):cases.add((a,b,g,j,d))
    assert cases=={(2,8,3,1,3),(3,15,3,1,3)}
    print('sparse 5, isolated packet 7, small dyadic part',sorted(cases))

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    verify()
