"""First and last sparse digits, with exponents below a candidate split."""
from math import prod

def small(p,J,coeff,h,k):
    D=prod(J)
    for a in range(2,36):
        P=p**(2*a-1)
        T=min(P,p**7)
        for c,e in coeff:
            for i in range(1,min(a-1,5) if e else 2):
                C=c+e*p**(2*i)
                for x in range(2,h):
                    z = 2**x*D*C % T
                    for y in range(2,k):
                        z0=z*3**y % T
                        if z0 not in (1,T-1):continue
                        s=-1 if z0==1 else 1
                        if all((j*2**x*3**y*P*(D//q)+s)%q==0 for q,j in J.items()):
                            yield x,y,a,c,e,i,s

def verify():
    pairs=[(a,b) for a in range(60) for b in range(60) for s in (1,-1)
           if all((j*2**a*3**b*(5005//p)+s)%p==0 for p,j in ((7,2),(11,1),(13,1)))]
    assert len(pairs)==10 and all(a%2 and b%2 for a,b in pairs)
    assert not list(small(5,{7:1,11:1},[(2,0)],47,33))
    assert not list(small(5,{7:2,11:1},[(2,0),(3,0),(2,1)],32,29))
    assert not list(small(7,{5:1},[(2,0),(1,1)],25,25))
    assert not list(small(7,{5:1,11:1},[(3,0)],17,11))
    print("Sparse run residue tests   4   survivors 0")

if __name__=="__main__":
    verify()
