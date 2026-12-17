"""Two sparse odd primes with two and three mixing."""
from fractions import Fraction as F
from sparse76 import few
from fewtwo79 import both

def parts(x):
    if not (x.m==4 and x.S==(2,3,5,7) and x.edges=={6} and x.sparse=={5,7}):
        return
    assert x.low==(2,2,3,3) and x.digit==(1,1,1,1) and not x.exact and x.dense==1
    return (x.row,)+tuple((*x.row[:x.start],u,v,3,3,1,1,a,b,0)
          for a,b in ((1,2),(2,1),(2,2),(3,1)) for u,v in ((44,2),(2,80)))
def verify():
    def c(x):return F(1,64)-F(1,x*x)
    def L(p,t):
        return min(p*i*c(p**2)+(p-1)*(t-i)*c(p**3) for i in range(1,t+1))
    R=F(1,10**8)+F(4,16)+F(73,64)-1-3*c(36)
    assert (R-7*c(49))//c(25)==17 and (R-5*c(25))//c(49)==18
    allowed=[(i,j) for i in range(1,5) for j in range(1,7) if L(5,i)+L(7,j)<=R]
    assert allowed==[(1,1),(1,2),(2,1),(2,2),(3,1)]
    assert not list(few(5,3,1,7,{},(2,2),(44,80)))
    assert not list(few(7,2,1,5,{},(2,2),(44,80)))
    assert not list(both(5,7,2,2,(44,80),(2,2)))
    print('Four fours, two sparse primes',R,allowed,'no small rectangle')
if __name__=='__main__':verify()
