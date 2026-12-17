"""Number of sixes for mixed five, four fours."""
from smallten74 import F,w,c,checks

def verify():
    for x in [0,1]:
        R=F(4,16)+F(1,7)+62*w+F(1,31500**2)-1
        R-=8*(c(10)+c(50))+(3-x)*c(42)+c(56)+c(63)+x*c(630)+c(875)
        R-=c(36)+c(500)+2*x*c(6)
        margin=1
        remaining=set()
        worst=None
        count=0
        for name,values,overlap,extra in checks(x):
            for s in range(2*x,40):
                room=38+2*x-2*s-2*(s%2)-len(values)
                if room<0:continue
                spent=(s-2*x)*(c(6)+c(18))+2*(s%2)*c(18)
                spent+=sum(map(c,values))+extra
                need=max(0,(s+3)//4-overlap)
                for a in range(1+(need>0)):
                    # On overlap with the hit at five, a different helper
                    # at denominator >=750 is guaranteed.
                    m=need if not a else max(1,need-1)
                    if room<m:continue
                    total=spent+(m-a)*c(12)+a*c(750)+max(0,room-m-3)*c(9)
                    count+=1
                    if total<=R:remaining.add(s)
                    if total-R<margin:
                        margin=total-R
                        worst=(s,name,m,a)
        print('Single seven, small dyadic part',x,count,worst,margin)
        assert remaining==({16} if x==0 else {12,14,16,18})


if __name__=="__main__":verify()
