"""Cost checks in a single seven packet profile with dyadically mixed five."""
from fractions import Fraction as F
from itertools import product
w=F(1,64)
def c(b):
    return w-F(1,b*b)

def checks(x):
    # (name, simultaneous lower bounds, maximum possible overlap with helpers,
    #  supplementary savings or replacement of the hit at three)
    yield 'no tens',[],0,16*c(20)-8*(c(10)+c(50))
    yield 'four extra', [20]*4,0,0
    yield 'six signs, two tens',[10,10,40,40,40,40],0,0
    yield 'six signs, no ten',[60]*5,5,0
    # With three neutral labels 30,60,60 the supplementary cost
    # from their dyadic block is at least 4 c(24) or
    # c(10)+c(18)+c(30), using at most four new labels.
    yield 'thirty',[30,60,60,10,18,30],6,0
    yield 'thirty, second pair', [30,60,60,20,60],3,0
    blocks=([10]*3,[20]*2)
    for extra in blocks if x else ([10],):
        yield 'six signs, one ten',[10]+[40]*4+extra,4,0
        yield 'q large',[10,40,80]+extra,0,0
        yield 'q=6, overlap',[10,60,120,24]+extra,3,0
        yield 'q large, omission',[10,90,18]+extra,0,c(180)-c(36)
        for second in blocks:
            yield 'q=1',[10,10,20]+extra+second,0,0

def verify():
    for x in [0,1]:
        R=F(4,16)+F(1,7)+61*w+F(1,31500**2)-1
        R-=8*(c(10)+c(50))+(3-x)*c(42)+c(56)+c(63)+x*c(630)+c(875)
        R-=c(36)+c(500)+2*x*c(6)
        assert R+F(1,4860**2)<F((5724,8098)[x],100000)
        assert R-w+F(1,4860**2)<F((4161,6535)[x],100000)
        margin=1
        worst=None
        count=0
        for name,values,overlap,extra in checks(x):
            for s in range(2*x,40):
                room=37+2*x-2*s-2*(s%2)-len(values)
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
                    if (x and s==14 and name=='q=6, overlap' and len(values)==7
                            and m==1 and not a and room==4):
                        total+=min(c(72)-c(36),c(36)-c(24),c(36)-c(12),c(36)-c(10),c(36))
                    count+=1
                    if total-R<margin:
                        margin=total-R
                        worst=(s,name,m,a)
        print('Single seven, small dyadic part',x,count,worst,margin)
        assert margin>0

    # The seven-active case has no proper companions and 33 slots.
    delta=1
    for s in range(17):
        for a in range(1+(s>0)):
            h=33-2*s-2*(s%2)
            n=(s+3)//4
            m=max(1,n-1) if a else n
            if m>h:continue
            cost=s*(c(6)+c(18))+2*(s%2)*c(18)
            cost+=(m-a)*c(12)+a*c(750)+max(0,h-m-3)*c(9)
            delta=min(delta,cost)
    print("Single five, small dyadic part",delta)
    assert delta>F(3441,100000)

if __name__=="__main__":
    verify()

