"""Exact budget for a higher mixed five between packets at 7 and 11."""
from math import lcm

B= lcm(10**6,*(i*i for i in [6,10,12,18,20,30,40,42,50,55,60,77,80,126,1386]))
W=B//64
R=311892*(B//10**6)


def c(b):
    assert B%(b*b)==0
    return W-B//(b*b)


def grid():
    for x in range(8):
        for U in range(max(3,7-2*x),17-2*x):
            C=2*x*(c(126)+c(6))+(U-1)*c(42)+c(55)
            if x==2 and U==3:
                C=4*(c(1386)+c(6))+2*c(77)+c(55)
            if x==0:
                yield (x,U,0,0,0),C,0,0
                continue
            for t in range(19-2*x):
                s=t+2*x
                for b in range(t%2,t+1,2):
                    p=2*b
                    for h in range((s+1)//2,38):
                        if h<9 and (s+h)%3:
                            continue
                        a=max(0,8-2*t-p)
                        z=max(0,s-h) if s<12 and h<9 and p==0 else 0
                        if z==h:
                            a+=1
                        yield (x,U,t,p,h),C+t*(c(18)+c(6))+p*c(18),max(a,z),h+3-U


def cases(x,U):
    L=8*(c(10)+c(50))
    yield 'shape',219*(B//1000),0
    for k in range(4,7):
        yield 'six'+str(k),L+k*c(40)+(6-k)*c(10),k
    T=c(30)+2*c(60)
    yield 'two',L+T+2*c(10)+c(20),3
    yield 'twos',L+2*T,6
    yield '30a',L+T+2*c(20),4
    yield '30b',L+T+2*c(30),5
    if U>=5:
        extra=0
        if x==1 and U==5:
            extra=2*(c(1386)-c(126))+4*(c(77)-c(42))
        yield '30-H',L+T+c(30)+extra,4
    yield 'q4',L+c(40)+c(80)+4*c(10),0
    if U>=5:
        yield 'q4-H',L+c(40)+c(80)+2*c(10),0
    yield 'two-ten',L+4*c(10)+2*c(20),0
    add=c(40) if x==2 and U==3 else 2*(c(30)-c(12))
    yield 'q1',L+4*c(10)+c(20)+add,0


def verify():
    assert B%64==0
    assert R*10**8 >= B + (B//16*4+B//7+B//11+53*W-B)*10**8
    costs={(x,U):list(cases(x,U)) for x in range(8) for U in range(17)}
    m={}
    for key,base,a,f in grid():
        for tag,L,r in costs[key[:2]]:
            gap=base+max(a,f-r)*c(12)+L-R
            assert gap>0,(key,tag)
            m[tag]=min(m.get(tag,(B,())),(gap,key))
    print('unit',B)
    for t in sorted(m):
        print(t,*m[t])


if __name__=='__main__':
    verify()
