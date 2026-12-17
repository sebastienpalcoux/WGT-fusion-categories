"""At least five even seven-positions if one companion pair occurs."""
from sevenrare import L
from itertools import combinations_with_replacement

def verify():
    targets={(1-sum(t))%L for t in combinations_with_replacement((6075,-13798485,-10935),3)}
    for a in range(3,40):
        def choices(p):
            for i in range(2 if p==3 else 1,39 if p==3 else 37):
                for sign in (-1,1):
                    d=sign*2**a*p**i
                    if d%7 in (5,6):yield d
        for x in choices(3):
            for y in choices(5):
                if x%7!=y%7:assert (x+y)%L not in targets
    print("Six fours, single seven    paired companions with three odd 0")
if __name__=="__main__":verify()
