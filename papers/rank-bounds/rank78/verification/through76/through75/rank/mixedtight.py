from smallten74 import F,w,c,checks
def verify():
 for x in [0,1]:
    R=F(4,16)+F(1,7)+63*w+F(1,31500**2)-1
    R-=8*(c(10)+c(50))+(3-x)*c(42)+c(56)+c(63)+x*c(630)+c(875)
    R-=c(36)+c(500)+2*x*c(6)
    gap=F(1)
    for name,values,overlap,extra in checks(x):
        if name=='no tens':continue
        if name=='four extra':
            values=[25]*6
        else:values=values+[25]*4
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
                gap=min(gap,total-R)
    print('Mixed five excess margin',x,gap)
    assert gap>0
 for q,p,a,minimum in [(5,7,2,32),(5,7,3,39),(7,5,2,29),(7,5,3,24)]:
    rows=[]
    for b in range(2,minimum+1):
        s=2**(a-1)*3**b*p
        g=3
        while q**(g-1)<=s+1:
            for epsilon in [-1,1]:
                if (s+epsilon)%q**(g-1)==(2**a*3**b*q**g+epsilon)%p==0:
                    rows.append((b,g,epsilon))
            g+=2
    print('Mixed',q,'alpha',a,'minimum beta',rows)
    assert rows and all(b==minimum for b,g,e in rows)
if __name__=='__main__':verify()
