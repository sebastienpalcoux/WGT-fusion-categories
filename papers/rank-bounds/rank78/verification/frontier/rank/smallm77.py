"""Small m over 2357 at rank 76. Improved helper bound and CRT ranges."""
from itertools import combinations,product
from fractions import Fraction as F

w=F(1,64)
def c(b):return w-F(1,b*b)

def small(m):
    H=4 if m==3 else 9
    strings=[(1,)] if m==0 else [(2,), (1,1)]
    if m==3:strings += [(3,), (1,2), (2,1), (1,1,1)]
    for a in range(2,10):
        P=5**(2*a-1)
        T=min(P,5**7)
        for digits in strings:
            for gaps in combinations(range(1,a-1),len(digits)-1):
                C=sum(d*5**(2*i) for d,i in zip(digits,(0,*gaps)))
                for x,y,z in product(range(2,H),range(11,59 if m==0 else 121),(-1,1)):
                    t=2**x*3**y
                    if (t*7*C+z)%T==0 and (t*P+z)%7==0:
                        yield m,x,y,z,a,digits,gaps

def verify():
    assert 2*c(6)+c(12)<0
    for m in range(4):
        R=F(1,10**8)+F(m,16)+F(1,7)+(68-m)*w-1
        R-=6*c(42)+2*c(6)+c(12)+(m>=2)*(c(36)+c(500))
        L=(1,2,2,3)[m]
        print('Allowance',m,R,float(R),R//c(25))
        assert R//c(25)<=17
        assert R<min(5*d*c(25)+4*(L+1-d)*c(125) for d in range(1,L+2))
        X=list(small(m))
        print('CRT survivors',m,X)
        assert X==([] if m!=3 else [(3,3,15,-1,2,(3,),())])

def parts(x):
    if x.m>3 or x.S!=(2,3,5,7) or x.J!={7:1} or 5 not in x.sparse:return
    if x.digit[2]>(1,2,2,3)[x.m]:return []
    if x.low[1]<11 or x.exact:return
    F=59 if not x.m else 121
    if x.low[1]>=F or x.low[0]>=9:return
    h=len(x.row)-9
    out=[(*x.row[:h+1],F,*x.row[h+2:])]
    if x.m<3:out.append((*x.row[:h],9,*x.row[h+1:]))
    elif x.low[0]==3:
        out.append((*x.row[:h],3,15,3,1,1,1,3,1,1))
    return out

if __name__=='__main__':verify()
