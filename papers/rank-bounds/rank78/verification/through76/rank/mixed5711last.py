"""Five proper labels in the union at seven and eleven."""
from math import gcd
from itertools import product

def verify():
    n=60
    L=16*9*25*gcd(*(p**n-1 for p in (2,3,5)))
    assert L==6814407600 and L%77==0
    assert all(pow(p,h+n,L)==p**h for p,h in ((2,4),(3,2),(5,2)))
    X={x%L for s,i,j in product((1,-1),range(2,64),range(2,62))
       for x in (s*2**i*3**j,) if (x-2)%11==0 and (2*x+1)%7==0}
    sizes=[]
    for t in (2,3):
        Y={y%L for s,i,j in product((1,-1),range(2,64 if t==2 else 62),range(2,62))
           for y in (s*t**i*5**j,) if (y+1)%77==0}
        Z={z%L for s,i in product((1,-1),range(2,64 if t==3 else 62))
           for z in (s*(5-t)**i*55,) if (z+1)%7==0}
        assert not any((1-x-y)%L in Z for x,y in product(X,Y))
        sizes.append((len(X),len(Y),len(Z)))
    assert sizes==[(124,124,20),(124,120,21)]
    print("Five proper labels at seven and eleven",sizes,"no matches")

if __name__=="__main__":
    verify()
