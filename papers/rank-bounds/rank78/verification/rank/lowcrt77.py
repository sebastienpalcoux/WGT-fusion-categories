"""Sparse CRT checks for the four-prime and small-m rank-76 tails."""
from fractions import Fraction as F
from sparse76 import few

def verify():
    def c(b):
        return F(1,64)-F(1,b*b)
    def top(m,J):
        return (F(1,10**8)+F(m,16)+sum(F(j,p) for p,j in J.items())
                +F(75-m-sum(p*j for p,j in J.items()),64)-1)
    def run(p,t):
        return min(p*i*c(p**2)+(p-1)*(t-i)*c(p**3) for i in range(1,t+1))
    for p,q,cost,K,T,floor in (
        (5,7,6*c(42)+2*c(6)+c(12)+c(36)+c(500),20,4,128),
        (5,11,3*c(36),16,3,36),
        (11,5,3*c(20),28,2,48)):
        R=top(4,{q:1})-cost
        assert R<(K+1)*c(p**2) and K<=p**2-3
        assert run(p,T+1)>R
        assert not list(few(p,T,2,0,{q:1},low=(2,11),high=(3,floor)))
        print("One sparse",p,"one packet",q,"R",R,"beta >=",floor)
    base=top(4,{})-3*c(36)
    assert base<23*c(25) and base<47*c(49)
    assert all((4*a+1)*c(25)+(6*(4-a)+1)*c(49)>base for a in (1,2))
    assert 17*c(25)+7*c(49)>base
    for p,A,q in ((5,3,7),(7,2,5)):
        assert not list(few(p,A,1,q,{},low=(2,2),high=(44,80)))
    R=base-run(5,3)-7*c(49)
    assert R<min(4*c(2**43)-3*c(36),4*(c(6)+c(3**40)))
    print("Both sparse, exceptional residual",R)
    assert top(2,{5:1,13:1})<19*c(49)
    assert not list(few(7,2,1,0,{5:1,13:1},low=(2,2),high=(118,128)))
    assert max(top(0,{5:1,7:2}),top(2,{5:1,7:2,11:1}))<25*c(169)
    print("Lower m CRT survivors",0)
if __name__=="__main__":
    verify()
