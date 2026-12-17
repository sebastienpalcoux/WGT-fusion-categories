"""Run lengths for a sparse five with packets at seven and thirteen."""
from itertools import product
from runcrt74 import small

def verify():
    solutions=[(a,b,z,c) for a,b,z,c,s in product(range(12),range(12),range(1,12,2),range(1,5),(-1,1))
               if (2**a*3**b*5**z*13+s)%7==0 and (2**a*3**b*5**z*7+s)%13==0 and
               (c*2**a*3**b*91+s)%5==0]
    assert len(solutions)==24 and all(a%2==0 for a,b,z,c in solutions)
    assert not list(small(5,{7:1,13:1},[(2,0),(1,1)],80,80))
    print("Sparse five with seven and thirteen   CRT classes",len(solutions),"small lifts 0")

if __name__=="__main__":
    verify()
