"""Small multiplicities at actual rank 77."""
from fractions import Fraction as F
from sparse76 import few
from singleshort75 import initial,lift

def exclusion(x):
    S,m,J,P,E=x.S,x.m,x.J,x.sparse,x.edges
    if S==(2,3,5,7) and m==2 and J=={5:1} and x.neighbours(7)=={2}:return 'mix72578'
    if S==(2,3,5,11) and m==3 and J=={11:1} and 10 in E:return 'mix51178'
    if S==(2,3,5,7,11,17) and J=={5:1,7:2,11:1,17:1}:return 'h7q78'
    if 11 in P and (S==(2,3,5,7,11) and J=={5:1,7:2} or S==(2,3,5,7,11,13) and J=={5:1,7:2,13:1}):return 'h7q78'
    if len(S)==5 and S[:4]==(2,3,5,7) and 1<=m<=2 and P=={S[-1]} and (
        J=={5:1,7:1} and S[-1] in (13,17,19) or J=={5:1,7:2} and S[-1] in (17,19)):
        return 'single78'
    if S==(2,3,5,7,11,13) and J=={5:1,7:2,11:1} and P=={13} and m<=2:
        return 'double71377'

def rule(x):
    S,m,J,P,E=x.S,x.m,x.J,x.sparse,x.edges
    if x.exact or E!={6} or min(x.low[:2])<2:return
    if S==(2,3,5,7,13):
        if m==0 and J=={5:1,7:1} and P=={13}:return (120,120)
        if m==2 and J=={5:1,13:1} and P=={7}:return (118,128)
        if m==3 and J=={7:1,13:1} and P=={5}:return (4,182)
    if S==(2,3,5,7,11,13) and m==2 and J=={5:1,7:1,11:1} and P=={13}:
        return (120,120)

def split(x):
    pair=rule(x)
    if not pair:return
    a,b=pair
    if x.low[0]>=a or x.low[1]>=b:return
    def raised(i,u):
        Y=list(x.row)
        Y[x.start+i]=u
        return tuple(Y)
    if x.m==3:return (raised(1,b),)
    return raised(0,a),raised(1,b)

def verify():
    w=F(1,64)
    c=lambda b:w-F(1,b*b)
    def R(m,J):
        return F(1,10**8)+F(m,16)+sum(F(j,p)for p,j in J.items())+(76-m-sum(p*j for p,j in J.items()))*w-1
    assert R(2,{5:1,7:2})<33*c(17**2)
    assert R(2,{5:1,7:1})<25*c(169)+c(20)+2*c(42)+min(2*c(9),c(12))
    assert R(2,{5:1,7:2,11:1})<25*c(169)
    for j in (1,2):
        T=initial(19,j,36)
        assert len(T)==1 and not lift(19,36,180,T)
        print('Nineteen index',j,'counts 1,0')
    for p,m,J,A,B,C in ((13,0,{5:1,7:1},1,120,120),
            (13,2,{5:1,7:1,11:1},1,120,120),
            (7,2,{5:1,13:1},2,118,128),
            (5,3,{7:1,13:1},3,4,182)):
        assert R(m,J)<((p-1)*(A+1)+1)*c(p*p) and R(m,J)<(p*p-2)*c(p*p)
        assert not list(few(p,A,1,0,J,low=(2,2),high=(B,C)))
        print('Digit sum and exponents',p,m,J,A,B,C)
    L=12*(c(14)+c(98))
    T=F(1,8820**2)+F(2,16)+F(1,5)+69*w-1-2*c(20)-c(45)-c(245)-2*c(6)-c(36)-c(196)-L
    assert T<F(2747,100000)<min(24*c(28)-L,L/6,3*c(28),2*c(56),4*c(14))
    print('Additional seven allowance',T)
    for n,x in ((4,0),(7,2),(10,4)):
        D=4*c(55) if n==4 else c(55)+6*c(110) if n==7 else 10*c(110)
        T=F(1,9900**2)+F(3,16)+F(1,11)+62*w-1-c(36)-c(100)-2*x*c(6)-D
        assert T<F('0.1668')
        print('Five allowance with n',n,T)

if __name__=='__main__':verify()
