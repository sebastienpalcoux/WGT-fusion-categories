"""Rank 75 with a mixed five and a complete packet at eleven."""
from fractions import Fraction as F
from packetmix76 import valid
def verify():
    w=F(1,64)
    def c(b):return w-F(1,b*b)
    L=8*(c(10)+c(50))
    assert L==F(1668,10000)
    for j in (1,2):
        R=F(1,10**8)+F(4,16)+F(j,7)+F(1,11)+(59-7*j)*w-1
        for x in range(9):
            N=([4,5,7][x] if x<3 else 2*x+3) if j==1 else ([6,7,9][x] if x<3 else 2*x+4)
            C=N*c(42)+2*x*c(6)+2*x*(c(66)-c(42))*(j==2)+(4*(c(77)-c(42)) if j==2 and x==3 else 0)
            D=(1+(x>0))*c(12)
            assert R-C<F(24847,100000) and R-C-D<F(23111,100000)
        C=17*c(10)+3*c(40)+6*c(42)+c(110)-c(42)+c(55)+2*c(6)+2*c(12)
        if j==1:assert R-C<F(5646,100000)
        out=[]
        for a in range(2,22):
            for b in range(2,22):
                g=3
                while 5**(g-1)<=2**(a-1)*3**b*77+1:
                    if valid(a,b,g,j):out.append((a,b,g))
                    g+=2
        print('Mixed five, j',j,'through 21',out)
        assert out==([(3,11,3),(13,21,3)] if j==1 else [])
    U=F(23111,100000)
    assert min(20*(c(10)+c(30)),L+10*c(25),18*c(20),16*c(50),9*c(20)+3*L/4,3*L/2,L+6*c(20))>U
    assert L+4*c(25)+min(2*c(10)+c(20),c(30)+2*c(60),4*c(40)+2*c(10))>U
    assert min(L+4*c(25)+c(30)+2*c(60),L+4*c(25)+4*c(40)+2*c(10))>F(24847,100000)
    print('Active and extra-position charges passed.')
if __name__=='__main__':verify()
