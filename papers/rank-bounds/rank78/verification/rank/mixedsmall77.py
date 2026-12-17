"""Exact costs for m<=3, support 2,3,5,7 and a dyadically mixed five."""
from smallten74 import F, w, c, checks

def verify():
    active=F(1668,10000)
    small=F(3516,100000)
    for m in range(4):
        R=F(m,16)+F(1,7)+(68-m)*w+F(1,6300**2)-1
        assert R < 24*c(30)
        for x in range(2):
            L=R-4*c(42)-c(63)-c(175)-2*x*c(6)
            if m>=2:L-=c(36)+c(100)
            if m==3:L-=x*c(150)
            print('active allowance',m,x,L,float(L))
            if m==3:
                assert L<F(23314,100000)
            elif not m or (m==1 and not x):
                assert L<active
            else:
                limit=F(1854 if m==1 else 1074 if not x else 3504,100000)
                assert L-active<limit<small
                assert limit<min(3*c(40),c(30)+2*c(60))
                if m==2 and x:
                    assert limit<4*c(10)+min(c(20),c(40))
                else:
                    assert limit<min(2*c(10)+c(20),c(10)+c(40))

    for x in range(2):
        R=F(3,16)+F(1,7)+65*w+F(1,31500**2)-1
        R-=8*(c(10)+c(50))+(3-x)*c(42)+c(56)+c(63)+x*c(630)+c(875)
        R-=c(36)+c(500)+2*x*c(6)
        results=[]
        for name,values,overlap,extra in checks(x):
            if name=='q=6, overlap':continue
            for s in range(2*x,22):
                room=41+2*x-2*s-2*(s%2)-len(values)
                if room<0:continue
                spent=(s-2*x)*(c(6)+c(18))+2*(s%2)*c(18)
                spent+=sum(map(c,values))+extra
                need=max(0,(s+3)//4-overlap)
                for a in range(1+(need>0)):
                    h=need if not a else max(1,need-1)
                    if room<h:continue
                    total=spent+(h-a)*c(12)+a*c(750)+max(0,room-h-10)*c(9)
                    results.append((total-R,s,name,h,a))
        worst=min(results)
        print('three fours, simultaneous costs',x,len(results),worst)
        assert worst[0]>F((13471,208)[x],1000000)

if __name__=='__main__':verify()
