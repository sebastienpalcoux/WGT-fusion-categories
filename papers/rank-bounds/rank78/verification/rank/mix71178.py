"""A higher mixed five at rank 77. All bounds use integer arithmetic."""
from math import lcm

B = lcm(10**6, *(i*i for i in [6,9,10,12,18,20,27,30,40,42,50,54,
                               55,60,77,80,126,512,2*5**8]))
W = B//64
R = 327517*(B//10**6)


def c(b):
    assert B%(b*b) == 0
    return W-B//(b*b)


def grid():
    for x in range(8):
        for U in range(max(3,7-2*x),17-2*x):
            if (x,U)==(2,3):
                continue
            C = 2*x*(c(126)+c(6))+(U-1)*c(42)+c(55)
            if x==0:
                yield (x,U,0,0,0),C,0,1
                continue
            for t in range(20-2*x):
                s = t+2*x
                for b in range(t%2,t+1,2):
                    p = 2*b
                    for h in range((s+1)//2,39):
                        if h<9 and (s+h)%3:
                            continue
                        a = max(0,8-2*t-p)
                        z = max(0,s-h) if s<12 and h<9 and p==0 else 0
                        f = h+3-U
                        if p==0 and 2*h==s:
                            if s%4:
                                continue
                            if z==h:
                                a=max(a,10-2*t)
                        yield (x,U,t,p,h),C+t*(c(18)+c(6))+p*c(18),max(a,z),f


def cases(x,U):
    L = 8*(c(10)+c(50))
    yield 'shape',219*(B//1000),0
    for k in range(4,7):
        yield 'six'+str(k),L+k*c(40)+(6-k)*c(10),0 if k==4 else k
    T = c(30)+2*c(60)
    yield 'two',L+T+2*c(10)+c(20),3
    yield 'twos',L+2*T,6
    yield '30a',L+T+2*c(20),4
    yield '30b',L+T+2*c(30),5
    if U>=5 and (x,U)!=(1,5):
        yield '30-H',L+T+c(30),4
        yield 'q4-H',L+c(40)+c(80)+2*c(10),0
    yield 'q4',L+c(40)+c(80)+4*c(10),0
    yield 'two-ten',L+4*c(10)+2*c(20),0
    yield 'q1',L+4*c(10)+c(20)+2*(c(30)-c(12)),0


def verify():
    assert B%64==0 and R*10**8>=B+(B//16*4+B//7+B//11+54*W-B)*10**8
    crt = {(a,b,g,xi)
           for a in range(20) for b in (2,3) for g in range(1,31,2)
           for xi in (1,-1)
           if (pow(2,(a-1)%20)*3**b*77+xi)%25==0
           if (2**a*3**b*5**g*11+xi)%7==0
           if (2**a*3**b*5**g*7+xi)%11==0}
    assert crt=={(16,2,29,1),(19,3,15,-1)}
    print('CRT',sorted(crt))
    costs={(x,U):list(cases(x,U)) for x in range(8) for U in range(17)}
    m={}
    for key,base,a,f in grid():
        x,U,t,p,h=key
        for tag,L,r in costs[x,U]:
            v = max(a,f-r)
            if 2*x+t==12 and p==0 and h==6:
                v=max(v,min(6,f+2-r))
            deficit=R-base-v*c(12)-L
            if deficit<0:
                continue
            m[tag]=max(m.get(tag,(0,())),(deficit,key))
            if x==0:
                assert U==7 and tag=='q4-H'
            if deficit*10**6>=3199*B and x:
                assert tag=='30a' and key==(1,5,4,0,6)
            assert deficit<2*(c(54)-c(18))
    for tag in sorted(m):
        d,key=m[tag]
        print(tag, (10**6*d)//B+1, key)
    assert (c(512)-c(12))*10**6>5371*B
    assert 8*(c(2*5**8)-c(50))*10**6>3199*B
    assert 3*(c(77)-c(42))+min(3*c(9),c(12)+c(6)+c(18))+3199*(B//10**6)>13356*(B//10**6)
    assert m['q4-H'][0]+c(12)<13356*(B//10**6)


if __name__=='__main__':
    verify()
