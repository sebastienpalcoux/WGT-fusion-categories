"""Dimension twice a square, at most three odd primes, actual rank 78."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd
import nonsquare as ns

def c5(m,t):
    assert 32*(10+5*t)-50*m<200
    h=32-m
    for r in range(t+1):
        b=32*(9+t+3*r)-25*m
        c=32*(1+4*t-3*r)-25*m
        if min(b,c)<0:continue
        for i,j,k in product(range(-m,m+1,2),repeat=3):
            x=96-5*i
            y=32-5*j
            z=32*(3+2*t-4*r)-25*k
            if min(h*b-x*x,h*c-y*y,b*c-z*z)<0:continue
            if h*b*c+2*x*y*z<h*z*z+b*y*y+c*x*x:continue
            yield r,i,j,k,h+2*x+b

def P(n):
    if n==7:return F(84,1000)
    if n==9:return F(4,36)+F(4,144)+F(1,324)
    if n==10:return F(5,36)+F(4,576)+F(1,144)
    if n==11:return F(6,36)+F(4,144)+F(1,324)
    if n==12:return F(7,36)+F(4,576)+F(1,144)
    return ns.phase(n)

def configurations(n):
    for b in (0,2,4,6,7,8,9):
        a=n-3*b
        for x in ([0] if a==0 else range(2,a//2+1)):
            if x in (3,5) or a-x in (3,5):continue
            yield a,b,x,2*P(x)+3*P(b)

def weight(n):
    return max((t[-1]for t in configurations(n)),default=F(0))
def refine(R):
 census,threecost,surplus,dyadic,j,i=ns.census,ns.threecost,ns.surplus,ns.dyadic,ns.j,ns.i
 raw=[]
 mixed=[]
 limits=Counter();near=Counter();final=set()
 for k,row in enumerate(census(R)):
  for u,w in row:
    if u<2:continue
    limits[k]+=1
    if k in (5,6):continue
    if k==1:
        assert w[:3]==(7,3,5) and w[-1]<12
        continue
    if k==0:t,v,m,h=w
    if k==2:p,t,v,m,h=w
    if k in (3,4):t,v,last,m,h,jj=w
    T=[3,5] if k==0 else [3,5,7] if k in (2,3) else [3,5,last]
    assert t==3 and v==5
    assert (k!=2 or p==7)
    M=m+8*(k==4)
    quota=lambda t:2*(t-1)
    N=2*(sum(T)-len(T))
    extra=[12,0,6,4,8*(last==7) if k==4 else 0][k]
    B=u-threecost(4 if k==4 else 8,h)-(surplus(F(M,32),h) if k>=3 else F(h,49))
    if k==0:B-=F(16,625)
    if k==2:B-=F(2,7)+F(8,625)
    if k==3:B-=F(8,625)+F(12,2401)
    if k==4:B-=F(8+extra,625)+F(quota(last),last**4)
    # already assigned vacuum/m/etc
    new=h+extra
    if k==3 and m==28 and jj==12:new-=1
    if k==3 and m==29:
      if jj==14:
        new-=1
        B+=F(1,256)
      else:
        assert jj==15
        B+=3*(F(1,1024)-F(1,256))
    if k==4 and M==28:
      new-=sum(1 for p in T if i(p,F(M,32))==4 and p<=7)
      B+=F(h+extra-new,4*3**4)
    if k in (0,2) and m in (22,25,28):
        new-=1
    assert new<=24
    if new>=16:
      assert k==0 or T[-1]==7
      mix=F(4,81 if new<=17 else 49)+F(8,625)+F(16,200)+F(new-16,49)
      if k==2:mix+=F(2,49)+F(12,49)
      if k in (3,4):mix+=F(quota(T[-1]),T[-1]**4)
      if k in (3,4) and M<=27 and new>=17:mix+=F(1,36)-F(1,49)
      mixed.append(B+mix)
      if new==24 and k==4:
        mixed.append(B+F(4,81)+F(8,625)+F(12,2401)+F(24,200))
      assert max(mixed)<2

    for dbl5 in range(1 if k==0 else 0,2):
      for large in range(2 if k>=2 else 1):
        s=14 if k==2 else 2*(T[-1]-1)
        added=8*dbl5+(2 if k==2 else 0)+s*large
        vv=F(8*(1+dbl5),625)
        if k==2: vv+=F(2*(1+large),7)
        if k>=3:vv+=F(s*(1+large),T[-1]**4)
        if k==3 and large==0 and not dbl5:min3=8
        elif k==2 and large==0 and not dbl5:min3=8
        elif k==4 and last==7 and large==0 and not dbl5:continue
        else:min3=8 if k==0 else 4
        h2=new-added
        if h2<0:continue
        if k==2 and not dbl5:
          H=dyadic(F(m,32),j(3,F(m,32)),j(5,F(m,32)))
          vv+=(2+F(1,49))*(F(1,64**2)-F(1,H**2))+(2-F(m,16))*(F(1,729)-F(1,81))
        assert h2+4<=24
        for n in range(min3,h2+5):
          if n<8 and n not in (4,6):continue
          if n<8 and k==2 and large==0 and not dbl5:continue
          b=h2+4-n
          for x in range(min(b,int(k>=3 and M<=27 and n>=8))+1):
             # Allow the extra p>=5 active positions at 1/64 if not too many
             vv0=weight(n) if n>=8 else F(n,81)
             loose=vv+vv0+F(x,36)+ns.ex(b-x)
             if k==0 and b>7: assert B+loose-F(8,625)<2
             if B+loose<2:continue
             fast=(k==3 and not dbl5 and not large and b-x<=10 or
                   k==4 and n<=6 and b-x<=12 or k==0 and b<=9)
             t0=vv+vv0+F(x,36)+(F(b-x,64) if fast else ns.ex(b-x))
             value=B+t0
             if value<2:continue
             near[k,m]+=1
             raw.append((k,m,dbl5,large,n,b,x,B+vv+F(x,36)))
 assert tuple(limits[k]for k in range(7))==(5,2,10,10,9,13,35)
 print("Initial exceptions",sorted(limits.items()),"maximum mixed bound",max(mixed))
 return raw

def u1(m,n,b,base):
    if m==28:
        assert F(m,16)+F(2,7)>2
        return
    if m==22:
        assert F(m,16)+F(4,7)+F(8,625)+F(4,81)>2
        assert base+F(4,81)-min(8*(F(1,625)-F(1,15625)),4*(F(1,81)-F(1,729)))<2
        return
    assert 23<=m<=27
    for a,t,x,u in configurations(n):
        if base+u+ns.ex(b)<2:continue
        if x in (0,2,4,6) and t in (0,2,4):
            if x==6:assert base+F(74,1000)+3*P(t)+ns.ex(b)<2
            continue
        assert (m,n,a,t,x)==(24,16,16,0,8)
        assert base+F(16,81)<2 and F(m,16)+F(2,7)+F(8,36)>2
    for I in range(2,6):
        for rec in intervals(m,b+n,n,I):
            _,_,_,v,w,d,jj=rec
            assert m==27 and n==8 and len(v)==4 and not w
            assert min(v)>=81 and any(t%3==0 and t%27 for t in d)
            assert F(24,min(v)**2)<F(1,81)

def active(n):
    for a,t,x,u in configurations(n):
        if x not in (0,2,4,6) or t not in (0,2,4): continue
        for (L,U,v),(l,z,w) in product(ns.fam(x),ns.fam(t)):
            if -6 in v:continue
            yield 2*L+3*l,2*U+3*z,v,w

def intervals(m,r,n,I,c=120):
    ds=ns.small(I,c)
    f=F(8,5**(2*I))
    T=2-F(m,16)-F(2,7)-f
    X=f if I>=5 else 0
    for L,U,v,w in active(n):
        if U+ns.ex(r-n)+ns.floors(m,I)<T or L>=T+X:continue
        U0=ns.floors(m,I)
        signed=not any(y%2==0 for y in v+w)
        if L==U and -6 not in v:
            gp=sum(F(3,2*y**2) for y in v)+sum(F(3,2*y**2) for y in w)
            B=0
            p=gp.denominator
            while p%3==0:B+=1;p//=3
            if p>1 or 2*3**B<=5**I:continue
            # Bound the dyadic exponent, stopping at 13.
            H=13
            for A in range(6,13):
                if I<5 and ((2**A*3**B*7-(-1)**(B+1))%5**(2*I-1) or (2**A*3**B*5**(2*I-1)-(-1)**(B+1))%7):continue
                H=A;break
            U0=(2+F(1,49)+F(1,125**2))/4**H+(2-F(m,16))/min(3**B,5**(2*I-1))**2
            if signed:
                if gp.numerator%3!=2:continue
                if I<5 and not any(A%2!=B%2 and (2**A*7*5**(2*I-1)*gp.numerator-(-1)**(B+1))%9==0 and (2**A*3**B*5**(2*I-1)-(-1)**(B+1))%7==0 for A in range(1,7)):continue
        elif signed and any(y==729 for y in v+w):
            # if there is only one pair having maximum denominator
            if (v+w).count(729)==2:continue
        # Search the remaining denominators in sorted order.
        def run(j,s,d,lo):
            if s+X<=0:return
            if s<=U0+(U-L)+F(j,(c+1)**2):
                if 6 in d:
                    if len([b for b in d if b>=12 and b%4==0 and b&(b-1)])+j<4:return
                yield (m,n,I,v,w,d,j)
                return
            if not j:return
            for pos in range(lo,len(ds)):
                b=ds[pos]
                if s>U0+U-L+F(j,b*b):break
                k=1+(b%2)
                if k<=j:
                    yield from run(j-k,s-F(k,b*b),d+(b,)*k,pos)
        yield from run(r-n,T-L,(),0)


def choices(k,n,b,B,H,kind,pp):
    if k==0:
        L5,R5,v=(
            (0,F(16,15625),1),
            (F(8,625),F(8,625)+F(8,15625),1),
            (F(8,625),F(8,625),1),
            (F(16,625),F(16,625),2))[kind]
        if kind==3 and H<2048 and (2*H*B)%125 not in (1,124):return
        L7=R7=0
        O=(2+F(1,9)+F(1,225**2))/H**2
    else:
        assert k==3
        L5,R5,v=(F(8,625),F(8,625),2) if kind else (0,F(8,15625),3)
        L7,R7=(F(12,2401),F(12,2401)) if pp else (0,F(12,117649))
        O=F(1,100000)+(F(1,256) if H==16 else F(3,H**2))
        if pp and kind and H<2048:
            if H*B*343%125 not in (1,124) or H*B*125%343 not in (1,342):return
    limit=120
    def legal(d):
        for p,e in ((2,1),(3,1),(5,v),(7,2+int(not pp))):
            if p==7 and k==0:break
            if d%p==0 and d%(p**e):return False
            while d%p==0:d//=p
        return d==1
    X=2-F(29,16)-F(n,81)-L5-L7
    L=R5-L5+R7-L7+O+F(3,16*B**2)
    ds=[d for d in range(8,limit+1) if legal(d)]
    def rec(t,r,lo,q):
        if r<=0:return
        if k==0 and r>L-F(q.count(8),64*B**2)+F(t,64):return
        if r<=L-F(q.count(8) if k==0 else 0,64*B**2)+F(t,(limit+1)**2):
            yield (k,n,b,B,H,kind,pp,q,t,float(r),float(L))
            return
        for i in range(lo,len(ds)):
            d=ds[i]
            if r>L+F(t,d*d):break
            u=1+(d%2)
            if u<=t:yield from rec(t-u,r-F(u,d*d),i,q+(d,)*u)
    yield from rec(b,X,0,())

def trial():
    for k in (0,3):
        for n in (8,10,12):
            b=13-n
            for B,H,kind,pp in product([9,27] if n==12 else [27],
                                       [2**i for i in range(4+int(k==0),12)],
                                       range(2 if k else 4),range(2 if k else 1)):
                yield from choices(k,n,b,B,H,kind,pp)

def u2(base):
    assert base+F(16,81)<2
    for a,t,x,w in configurations(16):
        if base+w>=2:assert (a,t,x)==(16,0,8)
    for j,x,y in product(range(5),range(2),range(2)):
        lower=F(28,16)+F(8,36)+F(2*j,324)+x*F(8,625)+y*F(12,2401)
        upper=lower+F(2*(4-j),2916)+(1-x)*F(8,15625)+(1-y)*F(12,117649)+F(1,100000)+F(1,4*729)
        assert not lower<2<=upper

def u3(t,b,base):
    assert b==7+(t==11)
    assert base+F(4,81)+F(b,64)-min(F(1,64)-F(1,100),2*(F(1,64)-F(1,81)))<2
    for x,y in product(range(2),repeat=2):
        q=16 if t==7 else 8
        lower=F(29,16)+F(4,81)+F(b,64)+x*F(q,625)+y*F(2*(t-1),t**4)
        upper=lower+(1-x)*F(q,15625)+(1-y)*F(2*(t-1),t**6)+F(1,100000)+F(3,16*729)
        assert not lower<2<=upper

def verify():
    assert __debug__
    for m,t in [(22,5),(25,6),(28,7)]:
        assert ns.j(5,F(m,32))==t
        assert list(c5(m,t))==([] if m<28 else [(2,20,4,12,0)])
    n0=Counter()
    for k,m,dbl,large,n,b,x,B in refine(78):
        assert x==0
        n0[k]+=1
        if k==2:
            assert dbl==0 and (large,n if large else 0,b if large else 0)==((1,4,0) if m==22 else (0,0,0))
            u1(m,n,b,B)
        elif k==4:
            assert m==21 and n==4 and large==0
            u3(7 if dbl else 11,b,B)
        elif m==28:
            assert (k,dbl,large,n,b)==(3,0,0,16,0)
            u2(B)
        else:
            assert k in (0,3) and m==29 and dbl==(k==0) and not large
            assert n in (8,10,12) and b==13-n
            assert B+F(n,81)+F(b,64)<2+F(194,10000)
            for a,t,j,w in configurations(n):
                if B+w+F(b,64)>=2:
                    assert j in (0,2,4,6) and t in (0,2,4) and 2*j==a
                    if j==6:assert B+F(74,1000)+F(b,64)<2
    assert not list(trial())
    print('Refined counts',sorted(n0.items()),'all excluded')

if __name__=='__main__':verify()
