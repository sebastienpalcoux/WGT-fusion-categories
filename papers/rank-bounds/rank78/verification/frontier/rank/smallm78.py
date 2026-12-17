"""Small multiplicities and a seven-packet with sparse five."""
from fractions import Fraction as F
from sparse76 import few
def accepts(x):
    return x.m<=3 and x.S==(2,3,5,7) and x.J=={7:1} and x.sparse=={5}
def exclusion(x):
    if accepts(x):
        A=(1,2,(2 if x.low[1]>=8 else 3),3)[x.m]
        if not x.m and x.low[0]<17 and x.low[1]<8:A=2
        if x.digit[2]>A:return 'smallm78' 
def parts(x):
    if not accepts(x) or x.exact:return
    a,b=x.low[:2]
    h=x.start
    if x.m==2 and a>=17 and b<9:
        return ((*x.row[:h+1],9,*x.row[h+2:]),)
    if b<11:return
    if x.m==3:
        assert a<=3 and b<=15 and x.low[2]<=3
        return ((*x.row[:h],3,15,3,1,1,1,3,1,1),)
    if a<9:
        return ((*x.row[:h],9,*x.row[h+1:]),)

def verify():
    w=F(1,64)
    c=lambda n:w-F(1,n*n)
    for m,A in enumerate((1,2,3,3)):
        R=F(1,10**8)+F(m,16)+F(1,7)+(69-m)*w-1
        R-=6*c(42)+2*c(6)+c(12)+(m>=2)*(c(36)+c(500))
        assert 2*c(6)+c(12)<0 and R<19*c(25)
        T=min(5*d*c(25)+4*(A+1-d)*c(125) for d in range(1,A+2))
        if not m:
            assert T+c(25)>R and 10*c(25)+c(512)-c(12)>R
            assert 5*c(25)+8*c(125)>R
        else:
            assert T>R
        if m==2:assert 15*c(25)>R
        if m in (0,2):
            bonus=min(c(243),4*(c(6)+c(486)))+2*(c(630)-c(42))
            assert R-min(bonus,-2*c(6)-c(12))<5*c(25)+(4 if not m else 8)*c(125)
        H=4 if m==3 else 9
        V=121 if m else 59
        L=[r for r in few(5,A,2 if m else 1,0,{7:1},low=(2,11),high=(H,V))
                if m!=2 or next(i for i in r[4][::-1] if i)!=3]
        assert L==([(3,15,1,2,(3,),None)] if m==3 else [])
        print(m,R,T,L)

if __name__=='__main__':verify()
