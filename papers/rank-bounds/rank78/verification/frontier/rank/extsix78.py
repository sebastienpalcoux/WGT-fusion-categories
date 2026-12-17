"""Further sparse and first-power tests for rank 77."""
from fractions import Fraction as F
from mixed6r77 import c,w,H,initial,raw,L7
from sparse76 import few
from copy import copy
import six77


def exclusion(x):
    if x.m==6 and x.S==(2,3,5,7,11,13) and x.J=={5:1,11:1,13:1} and x.neighbours(7)=={2}:
        return 'mix7111378'


def split(x):
    if (x.m!=6 or x.dense!=1 or not x.edges<={6} or x.exact or
            x.S[:4]!=(2,3,5,7) or len(x.S)!=5):return
    if x.S[-1]==13 and x.sparse=={5,13} and not x.edges and x.J in ({7:1},{7:2}):
        u=copy(x)
        u.edges={6}
        return six77.split(u)
    if (x.sparse=={5,7} and x.J=={13:1} or x.sparse=={5,17} and x.J in ({7:1},{7:2})):
        assert x.low[0]>=3 and x.low[1]>=2
        if x.low[0]>=112 or x.low[1]>=112:return
        return tuple((*x.row[:x.start],max(x.low[0],a),max(x.low[1],b),
                     *x.row[x.start+2:]) for a,b in ((112,2),(3,112)))


def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    for p,q,J,A in ((5,7,{13:1},1),(5,17,{7:1},1),(5,17,{7:2},2)):
        n=2+sum(h%2 for h in J.values())
        B=initial(J,n)+w-2*c(9)
        assert B<((A+1)*(p-1)+1)*c(p*p)+q*c(q*q)
        assert B<p*c(p*p)+(2*q-1)*c(q*q)
        assert raw(J)+w-H-q*c(q*q)<(p*p-2)*c(p*p)
        assert raw(J)+w-H-p*c(p*p)<(q*q-2)*c(q*q)
        assert not list(few(p,A,1,q,J,high=(112,112)))
        D=2*c(42) if J.get(7)==2 else 0
        T=raw(J)+w-D-min(F(11091,100000)+(n-1)*c(20),
                         F(12653,100000)+max(1,n-2)*c(20))
        assert T<((p-1)*2+1)*c(p*p)+q*c(q*q)
        print('Sparse pair',p,q,J,A,'cutoffs 112,112')
    J={5:1,11:1,13:1}
    T=initial(J,3)+w
    assert T<min(L7,36*c(14))
    assert 77-1-6-5-11-13-6<42
    pairs=set()
    for a in range(1,61):
        for b in range(60):
            M=5005*2**a*3**b
            if (M//14)%7 not in (1,6):continue
            for e in (-1,1):
                if all((M//q-e)%q==0 for q in J):
                    assert a>=17 or b>=11
                    pairs.add((a,b,e))
    print('Mixed seven CRT',sorted(pairs))
    assert raw(J)+w-min(F(11091,100000)+2*c(20), F(12653,100000)+c(20))<24*c(14)
    print('Further six-four checks passed.')


if __name__=='__main__':verify()
