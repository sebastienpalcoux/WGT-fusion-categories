"""Dyadic exponent two. Cases before the additional odd positions."""
from smallten74 import F,w,c,checks

def verify():
    survivors=set()
    for x in [0,1]:
        R=F(4,16)+F(1,7)+62*w+F(1,31500**2)-1
        R-=8*(c(10)+c(50))+(3-x)*c(42)+c(56)+c(63)+x*c(630)+c(875)
        R-=c(36)+c(500)+2*x*c(6)
        for name,values,overlap,extra in checks(x):
            for s in (12,14,16,18):
                room=38+2*x-2*s-len(values)
                if room<0 or 38+2*x-2*s<6+2*x:continue
                spent=(s-2*x)*(c(6)+c(18))+sum(map(c,values))+extra
                need=max(0,(s+3)//4-overlap)
                for a in range(1+(need>0)):
                    m=need if not a else max(1,need-1)
                    if room<m:continue
                    total=spent+(m-a)*c(12)+a*c(750)+(room-m)*c(9)
                    if total<=R:
                        if name=='q=6, overlap':continue
                        assert x==1
                        survivors.add((s,name))
                        if name in ('no tens','six signs, no ten'):
                            assert s==16 and total+(room-m)*(c(12)-c(9))>R
    assert survivors=={(14,'q=1'),
            *((16,k) for k in ('no tens','four extra','six signs, no ten',
                                'six signs, one ten','thirty','thirty, second pair'))}
    print("Four fours, mixed five, dyadic exponent two",len(survivors),"types")
if __name__=="__main__":verify()
