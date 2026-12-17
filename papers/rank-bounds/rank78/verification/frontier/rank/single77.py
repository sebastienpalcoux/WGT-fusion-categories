from fractions import Fraction as F
def verify():
    w=F(1,64)
    def c(b):return w-F(1,b*b)
    for q,p,j,m in ((7,13,1,1),(7,13,1,2),(7,17,2,1),(7,17,2,2),(11,13,1,4)):
        R=F(1,10**8)+F(m,16)+F(1,5)+F(j,q)+(70-m-q*j)*w-1
        d=(2*p-1)*c(p*p)+(j==1)*2*c(20)+min(2*c(9),c(12))-R
        assert d>0
        print('Sparse',q,p,j,m,d,float(d))
if __name__=='__main__':verify()
