"""The signed degree inputs to the three mixed, minimum-zero tests."""
from degrees import *

def top_pair(p,M,hs):
    for a,b in combinations_with_replacement(signed,2):
        s=a+b
        for h in hs:
            if s%(16*h) or h%gcd(a,b) or (s-8*h)%M:
                continue
            if p!=3:
                possible=[j for j in (a,b) if j%(105//p)==0 and j%(p*p)]
                modulus=p*p if h%p==0 else p
                if not any((sum(j*c for j,c in zip(possible,B))-8*h)%modulus==0
                           for B in product((0,1),repeat=len(possible))):
                    continue
            yield a,b,h
def inputs(p,M,hs):
    fixed=set()
    pair=set()
    double=set()
    for x,h in mixed(p,M,hs):
        for y in permutations(x):
            fixed.add(y+(h,))
            if y[1]==y[2]:
                pair.add(y+(h,))
    for a,b,h in top_pair(p,M,hs):
        for i,j in ((a,b),(b,a)):
            for c in signed:
                double.add((i,c,c,j,h))
    return [fixed,pair,double]
def run():
    for p,M,hs in tests:
        for name,choices in zip(('fixed','fixedpair','doublepair'),inputs(p,M,hs)):
            print(name,p,len(choices))
            with open(name+'-'+str(p)+'.degrees','w')as out:
                for x in sorted(choices):print(*x,file=out)
    with open('extra.degrees','w')as out:
        for i in all_odd:print(i,file=out)
if __name__=='__main__':run()
