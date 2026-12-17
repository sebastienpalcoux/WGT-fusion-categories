"""A proper power obstruction for the doubled eleven packet."""
from eleven import weights
from qmom77 import d,lift,modulus

def verify():
    R=set(weights());m=60;counts=[len(R)]
    for n in (180,540,1620):
        R=lift(R,m,n,m==60)
        counts.append(len(R));m=n
    Z,u,v=modulus(n)
    assert (u,v)==(4,5)
    small=sorted(min(d(t) for t in r if t[0]<u and t[1]<v) for r in R)
    assert counts==[5,5,5,5] and len(small)==5 and max(small)==49896
    assert max(small)**4<385*min(2**60*3**4,2**10*3**31)
    print('Doubled eleven lifts',counts,'exact minima',small)

if __name__=='__main__':verify()
