"""All ranks for simultaneous ordinary 5, 11 and 13."""
from itertools import product
from qmom77 import lift, modulus, d

def verify(rows,codes):
    R = [tuple(codes[x] for x in r) for r in rows]
    assert len(R)==6
    for m,n,count in [(60,180,6),(180,540,10),(540,1620,6)]:
        R = lift(R,m,n,m==60)
        assert len(R)==count
    _,a,b = modulus(1620)
    assert (a,b)==(4,5)
    U = [min([d(t) for t in r if t[0]<a and t[1]<b] or [0]) for r in R]
    assert min(U)>0 and max(U)==429
    assert all(max(t[0] for t in r)>=5 and max(t[1] for t in r)>=3 for r in R)
    assert 429**4<2**35
    for x,y,e in product(range(5,35),range(3,35),(-1,1)):
        M = 715*2**x*3**y
        assert M>=429**4 or any((M//p+e)%p for p in (5,11,13))
    print('Packets 5,11,13 at index one, all ranks. Lifts 6,10,6. Exact minimum at most 429. No CRT pair.')

if __name__=='__main__':
    from five1113 import quartets
    verify(*quartets())
