"""Exact checks for the m=4 mixed profiles at rank 75."""
from smallten74 import F,w,c,checks

def verify():
    allowance=F(4,16)+F(1,7)+63*w+F(1,6300**2)-1
    a=4*c(42)+c(63)+c(175)+c(36)+c(100)
    L=F(26439,100000)
    assert allowance-a<L and allowance-a-2*c(6)-c(150)<L
    assert 24*c(30)>allowance-a-2*c(6)
    A=8*(c(10)+c(30)+c(15))
    assert A+2*c(15)>L
    assert A+2*(min(4*c(20),c(10)+3*c(30))-2*(c(10)+c(30)))>L
    assert 20*c(20)+4*(c(25)-c(20))>L
    assert 18*w-16*F(1,50**2)>L
    assert 18*c(20)+4*(c(10)+c(50))>L
    assert 14*(c(10)+c(50))>L
    assert 12*(c(10)+c(50))+2*c(20)>L
    assert 8*(c(10)+c(50))+8*c(20)>L
    L7=12*(c(14)+c(98))
    delta=F(6566,100000)
    assert F(4,16)+F(1,5)+65*w+F(1,8820**2)-1-2*c(20)-c(45)-c(245)-c(36)-c(196)-L7 < delta
    assert min(27*c(28),27*c(28)+6*(c(14)+c(98)),18*(c(14)+c(98)),L7+6*c(28))>L7+delta
    for j in [1,2]:
        R=F(1,10**8)+F(4,16)+F(j,7)+F(1,11)+(59-7*j)*w-1
        for x in range(0,9):
            n=([4,5,7][x] if x<3 else 2*x+3) if j==1 else ([6,7,9][x] if x<3 else 2*x+4)
            C=n*c(42)+2*x*c(6)+2*x*(c(66)-c(42))*(j==2)+(4*(c(77)-c(42)) if j==2 and x==3 else 0)
            assert R-C<min(A,26*w-F(4,25)+c(12))
    for x in [0,1]:
        R=F(4,16)+F(1,7)+63*w+F(1,31500**2)-1
        R-=8*(c(10)+c(50))+(3-x)*c(42)+c(56)+c(63)+x*c(630)+c(875)
        R-=c(36)+c(500)+2*x*c(6)
        remaining=set()
        for name,values,overlap,extra in checks(x):
            for s in range(2*x,40):
                room=39+2*x-2*s-2*(s%2)-len(values)
                if room<0:continue
                spent=(s-2*x)*(c(6)+c(18))+2*(s%2)*c(18)
                spent+=sum(map(c,values))+extra
                need=max(0,(s+3)//4-overlap)
                for a in range(1+(need>0)):
                    m=need if not a else max(1,need-1)
                    if room<m:continue
                    total=spent+(m-a)*c(12)+a*c(750)+max(0,room-m-3)*c(9)
                    if name=='no tens':assert total+16*(c(40)-c(20))>R
                    if total<=R:remaining.add(s)
        print('Mixed five, companions',x,sorted(remaining))
        assert remaining==({12,14,16} if x==0 else {10,12,13,14,15,16,17,18})
    remaining=set()
    for s in range(18):
        for a in range(1+(s>0)):
            h=35-2*s-2*(s%2)
            n=(s+3)//4
            m=max(1,n-1) if a else n
            if m>h:continue
            cost=s*(c(6)+c(18))+2*(s%2)*c(18)
            cost+=(m-a)*c(12)+a*c(750)+max(0,h-m-3)*c(9)
            assert cost+12*(c(98)-c(14))>delta
            if cost<=delta:remaining.add(s)
    print('Mixed seven',sorted(remaining))
    assert remaining=={10,12,13,14,15,16}

if __name__=='__main__':verify()
