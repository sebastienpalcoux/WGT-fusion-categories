#!/usr/bin/env python3
"""Square-free part three, through rank 78. Python 3.10+ with assertions.
All comparisons are exact. The sole floating conversions format the output.
R is the largest rank to exclude.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, floor


R = 78
primes = [p for p in range(3, 37, 2) if all(p % t for t in range(2,p))]

def report(name, table, bound):
    value, data = max(table)
    print(f"{name}, {len(table)} substitutions: {value} < {bound} ({float(value):.9f} at {data})")
    if value >= F(bound):
        raise ArithmeticError("claimed strict upper bound exceeded")

def test3(R):
    # In the last two rows 5 and 7 represent the smaller and larger prime.
    # L gives uniform bounds once those primes are nonsimple.
    a0=[]
    for z in range(14):
        h=[0]*10+[6,10,10,13]
        h=h[z]
        y=F(3*z,16)+F(12,625)+F(h,324)+F(R-12-3*z-h,32)
        a0.append((y,(z,h)))
    a1=[]
    for t,u in permutations(primes[1:],2):
        if 3*(t+u-2)>=R:continue
        for m,small,e in product(range(24),(0,1),(0,3)):
            if t<u and small:continue
            l=(3 if m<=14 else 6)+(3 if small and m and 2*t<=u**2 else 0)
            a=1+m//3
            w=0 if not m else 4 if m>=15 else 2
            h=R-1-a-l-3*(t-1)-e-(3 if small else 6)*(u-1)-m
            if h<0:continue
            Ct=F(3,t) if e else F(3*(t-1),2*t**2)
            Cu=F(3*(u-1),u**4) if small else F(3*(u-1),u**2)
            y=Ct+Cu+F(1,10000)+F(1,525**2)+F(l-1-w,81)+F(w,45**2)+F(a,144)+F(m,9)+F(h,16)
            a1.append((y,(t,u,m,small,e,h)))
    a2=[]
    for m in range(1,20):
        a=7 if m>=15 else 4
        y=F(368,1000)+F(m,9)+F(a,144)+F(R-42-m-a,16)
        a2.append((y,m))
    a3=[]
    a4=[]
    L={2:36,5:225,7:441}
    for m,V in product(range(1,24),[(2,5),(2,7),(5,7),(2,5,7)]):
        e=1+(m>=15)
        l=3*ceil(F(1+e*len(V),3))
        j0=0 if len(V)==3 else max(1,ceil(F(m,3)) if 2 not in V else m-8)
        for x in range(1 if m>=15 else 3):
            j=max(j0,2*(x>0))
            h=R-42-m-l-3*x-j
            if h<0:continue
            y=(F(368,1000)+F(1,10000)+F(l-1-e*len(V),81)+e*sum(F(1,L[v]**2) for v in V)
               +F(m,9)+F(3*x,8)+F(2*(x>0),100**2)+F(j-2*(x>0),144)+F(h,16))
            a3.append((y,(m,V,x,h)))
        for k,j in ([(2*e,j0)] if len(V)==2 else [(3*e,4),(4*e,3)]):
            l=3*ceil(F(1+k,3))
            h=R-30-m-l-j
            if h<0:continue
            y=(F(27,1000)+F(1,10000)+F(l-1-k,81)+F(k,36**2)
               +F(m,9)+F(j,60**2 if len(V)==3 else 144)+F(h,16))
            a4.append((y,(m,V,l,k,j,h)))
    return [a0,a1,a2,a3,a4]


@lru_cache(None)
def possible_denominators(A,B,I,J):
    S = set()
    for a,b,i,j in product(range(A+1),range(B+1),
                            [0]+list(range(I,2*I)),[0]+list(range(J,2*J))):
        n=2**a*3**b*5**i*7**j
        if 5<=n<5000:
            S.add(n)
    items=[]
    for n in sorted(S):
        if n%3==0:
            items.append((F(1,n*n),1,(n,),int(n%3**B==0)))
        else:
            items.append((F(3,n*n),3,(n,n,n),0))
            if (2*n)%2**(A+1):
                items.append((F(3,2*n*n),3,(n,2*n,2*n),0))
    return sorted(items,key=lambda item:-item[0]/item[1])

def sparse_final(R=78):
    Q=Counter()
    for m in (15,18,21):
      for k,j in [(8,3),(6,4)]:
        r=R-30-m-9-j
        for a in range(r+1):
          if F(m,9)+F(a,16)>=3:continue
          if F(m,9)+F(a,16)+F(29,1000)+F(r-a,36)+F(8-k,81)<3:continue
          for A,B,I,J in product(range(2 if k==8 else 5,16),range(2,10),
                                 range(2,7),range(2,7)):
            if A==B==2:continue
            H,N=2**A,3**B
            if A<15 and B<9:
                if J<6 and H*N*7**(2*J-1)%125 not in (1,124):continue
                if I<6 and H*N*5**(2*I-1)%343 not in (1,342):continue
            U=F(1,(H*N*125*343)**2)
            U+=F(2,(N*5**(2*I-1))**2)+F(2,(N*7**(2*J-1))**2)
            U+=F(k-6,(N*min(5**I,7**J))**2)
            U+=F(1,(H*3*5**I)**2)+F(j-3,(H*3*7**J)**2)
            U+=F(1,(3*25*343)**2)+F(1,(3*49*125)**2)
            t=3-F(m,9)-F(a,16)
            L=F(0)
            for weight,cut in [(F(2,(H*N)**2),A==15 or B==9),
                               (F(12,5**(2*I)),I==6),(F(18,7**(2*J)),J==6)]:
                t-=weight
                if cut:L+=weight
            if t+L<=0 or t>U+F(8-k,N*N)+F(r-a,36):continue
            items=possible_denominators(A,B,I,J)
            def run(rem,last,s,d,q):
                if s+L<=0 or rem<0 or rem+q<8-k:return
                if s<=U+F(rem,5000**2):
                    Q[m,k,a,x,A,B,I,J,d,rem]+=1
                    return
                if rem==0:return
                for index in range(last,len(items)):
                    w,c,b,isf=items[index]
                    if w*rem/c+U<s:break
                    run(rem-c,index,s-w,d+b,q+isf)
            for x in range(a%3,a+1,3):
                if x and A==2:continue
                run(r-a+8-k-2*x,0,t-F(2*x,64),(),0)
    return Q


def elementary():
    a0, a1, a2, a3, a4 = test3(R)
    report("Three primes",a0,3)
    simple=[]
    small=[]
    for v,(t,u,m,s,e,h) in a1:
        if not e:
            if h<3*(t-1):continue
            v-=3*(t-1)*(F(1,16)-F(1,t*t))
        if not s and u==5:v-=F(12,25)-F(196,1000)
        if v>=3:
            assert (t,u,s,e)==(7,5,1,3) and m
            assert F(R,81**2)<F(1,36)
            if m%3:continue
            j=1+m//3
            l=6 if m<15 else 9
            assert h==R-1-j-l-21-12-m
            n=3+h%3
            p=(-1-j)%4
            if h<max(n,p):continue
            v=(F(3,7)+F(12,625)+F(1,10000)+F(1,525**2)+F(l-1,81**2)
               +F(j,48**2)+F(m,9)+min(F(h-n,16)+F(n,32),F(p,256)+F(h-p,16)))
        simple.append((v,(t,u,m,s,e,h)))
    report("One simple prime",simple,3)
    report("Ternary part three",[(v-F(164,1000),m)for v,m in a2],3)
    for v,(m,V,x,h) in a3:
        v-=F(164,1000)
        if v>=3:
            e=1+(m>=15)
            l=3*ceil(F(1+e*len(V),3))
            assert m%3 and v-3*(F(1,16)-F(1,81))<3
            u={2:36,5:225,7:441}
            assert F(1,10000)+F(l-1-e*len(V),81)+e*sum(F(1,u[i]**2) for i in V)<F(1,36)
            continue
        small.append((v,(m,V,x,h)))
    report("At least 42 active",small,3)
    return a4

def sparse(a4):
    missed=[]
    for v,(m,V,l,k,j,h) in a4:
        if len(V)==2 and 2 in V and h>=5:
            missed.append((v-F(5,16)+F(3,81)+F(2,300**2),(m,V,l,k,j,h)))
    for m in range(1,24):
        e=1+(m>=15)
        j=1+m//3
        for case in range(3):
            k=2*e if case==0 else 3*e
            l=3*ceil(F(1+k,3))
            y=1+(case==2)
            H=4 if case==2 else 32
            N=81 if case==1 else 9
            r=R-30-l-m-j-y
            if r<0:continue
            x=r%3+3*(H>=16)
            if r<x:continue
            w=F(1,10**6)+F(2*e,1125**2)+F(k-2*e,(N*25)**2)+F(l-1-k,N*N)
            fixed=w+F(27,1000)+F(j,(3*H)**2)+F(y,300**2)+F(m,9)
            v=fixed+F(r-x,16)+F(x,32)
            if v>=3:
                assert v-3*(F(1,16)-F(1,N*N))<3
                assert w<F(1,36)
                if m%3:continue
                assert (m,case,j,r)==(21,0,8,12)
                v=fixed+F(9,16)+F(3,32**2)
            missed.append((v,(m,case,k,j,r)))
    report("Sparse, two witness sets",missed,3)

    later=set()
    for v,(m,V,l,k,j,r) in a4:
        if len(V)!=3:continue
        x=r%3+3*(k%3==0)
        if x>r:continue
        if m<=14:
            if v-F(x,32)<3:continue
            assert v-F(x,32)-3*(F(1,16)-F(1,81))<3
            assert F(1,10000)+F(k,36**2)+F(l-1-k,81)<F(1,36)
            if m%3:continue
            assert m==12 and k==4 and r==27
            assert F(m,9)+F(r,16)>=3 and v-F(3,32)<3
            continue
        assert l==9
        for z in range(0,r-x+1,3):
            y=F(29,1000)+F(8-k+z,81)+F(m,9)+F(r-x-z,16)+F(x,32)
            if y<3:continue
            if F(1,500)+F(8-k+z,81)>F(7,100):
                assert (m,k,z,r)==(23,8,6,13)
                assert F(m,9)+F(29,1000)+F(6,81)+F(3,16)+F(4,32)<3
                assert 3-F(m,9)-F(6,16)<F(7,100)
            if m%3==0:later.add(m)
    print("Sparse, three witness sets", sorted(later))
    assert later=={15,18,21}

def finish(Q):
    cnt=Counter()
    for (m,k,a,x,A,B,I,J,d,rem), num in Q.items():
        assert num==1 and (m,a,x,d.count(6))==(21,9,0,3)
        if k==6:
            assert A>=5
            cnt['five positions']+=1
        elif A>=4 and any(n%2 for n in d):
            cnt['odd denominator']+=1
        elif A>=4:
            assert A==15 and not rem and all(n%256!=0 for n in d)
            cnt['dyadic bound']+=1
        else:
            assert k==8 and not rem and B==9 and I==2
            H,N=2**A,3**B
            lo=3-F(m,9)-F(a,16)-sum(F(1,v*v)for v in d)-F(12,5**(2*I))-F(18,7**(2*J))-F(2,(H*N)**2)
            hi=lo+F(2,(H*N)**2)+F(18,7**(2*J))*(J==6)
            lo-=F(1,(H*N*125*343)**2)+F(2,(N*5**(2*I-1))**2)+F(2,(N*7**(2*J-1))**2)
            lo-=F(k-6,(N*min(5**I,7**J))**2)+F(1,(3*25*343)**2)+F(1,(3*49*125)**2)
            b=3*H*5**I
            assert F(1,(9*b)**2)<lo
            assert not any(lo<=F(1,(i*b)**2)<=hi for i in range(1,9))
            cnt['last witness']+=1
    print("Final weight prefixes",sum(cnt.values()),sorted(cnt.items()))
    assert sum(cnt.values())==49

def verify():
    if not __debug__:raise RuntimeError('Assertions required')
    sparse(elementary())
    finish(sparse_final(R))

if __name__=='__main__':verify()
