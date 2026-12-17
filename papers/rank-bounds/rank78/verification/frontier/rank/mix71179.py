"""Integer comparison for one mixed five and packets at seven and eleven."""

if not __debug__: raise RuntimeError("Enable assertions")
from math import lcm

B=lcm(10**6,*(b*b for b in (6,9,10,12,18,20,25,30,40,42,50,54,55,60,80,110,126,350,2*5**8)))
R=343142*(B//10**6)
gain=3199*(B//10**6)

def c(b):
    assert B%(b*b)==0
    return B//64-B//(b*b)

def grid():
    for x in range(8):
        for U in range(max(3,7-2*x),17-2*x):
            if (x,U)==(2,3):
                continue
            C=2*x*(c(126)+c(6))+(U-1)*c(42)+c(55)
            if not x:
                yield (x,U,0,0,0),C,0,0
                continue
            for t in range(20-2*x):
                s=2*x+t
                for p in range(2*(t%2),2*t+1,4):
                    for h in range((s+1)//2,40):
                        if h<9 and (s+h)%3:
                            continue
                        a=max(0,8-2*t-p)
                        z=max(0,s-h) if s<12 and h<9 and p==0 else 0
                        if not p and 2*h==s:
                            if s%4:continue
                            if z==h:a=max(a,10-2*t)
                        yield (x,U,t,p,h),C+t*(c(6)+c(18))+p*c(18),max(a,z),h+3-U

def cases(x,U):
    yield 'R0',0,0
    yield 'extra-six',4*c(25)+2*c(10)+4*c(40),6
    yield 'extra-thirty',4*c(25)+c(30)+2*c(60),3
    yield 'extra-ten',4*c(25)+2*c(10)+c(20),0
    yield 'free',6*c(60)+c(30)+2*c(60),9
    for y in range(3):
        if U<3+2*y or (x+y>=2 and 2*x+U<=7):
            continue
        # Replace the coarse H costs on identified pairs.
        add=2*y*(c(350)-c(42))
        adjust=c(55)-c(42)
        credit=add-(adjust if y else 0)
        n=4-2*y
        yield 'twoten',4*c(10)+2*c(20)+n*c(50)+credit,n
        if y>1:continue
        n=2-2*y
        yield 'thirty',2*c(30)+4*c(60)+n*c(50)+credit,n+6
        yield 'onesign',2*c(10)+5*c(40)+n*c(50)+credit,n+5
        small=2*c(10)+c(40)+c(80)+n*c(50)
        yield 'other',small+2*c(40)+credit,n+2
        if 2*x+U>=8:
            extra=max(0,5+2*y-U)
            yield 'in11',small+extra*c(50)+add+2*(c(110)-c(42))-adjust,n+extra
        extra=max(0,8+2*y-U)
        yield 'other6',small+extra*c(40)+credit,n+extra

def verify():
    assert R*10**8>=B+(B//4+B//7+B//11+55*(B//64)-B)*10**8
    L=8*(c(10)+c(50))
    assert gain<min(2*(c(54)-c(18)),8*(c(2*5**8)-c(50)))
    limits={}
    for key,C,a,f in grid():
        x,U,t,p,h=key
        for r in range(13):
            if x==0:
                extra=0 if r else min(c(12)+c(6)+c(18),3*c(9))
            else:
                v=max(a,f-r)
                if 2*x+t==12 and p==0 and h==6:
                    v=max(v,min(6,f+2-r))
                extra=v*c(12)
            bound=R-L-C-extra
            limits[x,U,r]=max(limits.get((x,U,r),(-B,())),(bound,key))
    gaps={}
    for x,U,r in limits:
        if r:continue
        for label,cost,n in cases(x,U):
            bound,key=limits[x,U,n]
            gap=cost+gain-bound
            if label.startswith('extra-'):gap=cost-bound
            if label=='R0':
                gap=233*(B//1000)-L-bound
            assert gap>0,(label,key,n,gap)
            gaps[label]=min(gaps.get(label,(B,())),(gap,key))
    for label,(gap,key) in sorted(gaps.items()):
        assert gap*10**6>192*B
        print(label,'minimum excess in millionths at least',gap*10**6//B,'at',key)

if __name__=='__main__':verify()
