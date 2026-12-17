#!/usr/bin/env python3
"""Rational substitutions in the nonsquare part of Rank-extended.
All comparisons are exact. The sole floating conversions format the output.
R is the largest rank to exclude.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import ceil, floor


R = 77
primes = [p for p in range(3, 37, 2) if all(p % t for t in range(2,p))]

def report(name, table, bound):
    value, data = max(table)
    print(f"{name}, {len(table)} substitutions: {value} < {bound} ({float(value):.9f} at {data})")
    if value >= F(bound):
        raise ArithmeticError("claimed strict upper bound exceeded")

def i(p,s):
    return max(1,ceil((12*p*s-7*p+5)/(p+1)))

def j(p,s):
    return max(1,ceil((12*p*s-4*p+8)/(p+1)))

def dyadic(s,j1,j2):
    assert s < 1
    a = 8
    while 2*s+F(4*(1+j1+j2),a*a) > 2:
        a *= 2
    return a

def surplus(s,h):
    d = min(h,ceil(4*(2-2*s))-1)
    return F(d,36)+F(h-d,49)


def threecost(j,h):
    if j==4 and h<=11 or j==8 and h<=4:
        return F(j,81)
    if j==8 and h<=6:return F(1,10)
    return F(j,49)
def costt(p,j,h):
    if p==3:return threecost(j,h)
    return F(j,p**4)
def expensive(p,f):
    if f:return F(2*p,p**2)
    return F(p-1,2*p*p)
def census(R):
    # The seven rows occur in the order U0, U1 (f=0,2), U2, U3, U4 (z=0,2).
    # Widening the prime list does not change these loops, by N(T)<R.
    cases=[[] for k in range(7)]
    for T in combinations(primes,2):
        t,u=T
        if 4*(t+u-2)>=R:continue
        for m in range(8,30):
            s=F(m,32)
            a,b=j(t,s),j(u,s)
            A=dyadic(s,a,b)
            h=R-4-m-a-b-4*(t+u-2)
            if h<0:continue
            B=sum(costt(p,4*(p-1),h) for p in T)
            U=2*s+(2+F(1,t*t)+F(1,225**2))/A**2+(2-2*s)/t**4+B+F(h,49)
            cases[0].append((U,(*T,m,h)))
    # U1 to U3
    for T in combinations(primes,3):
        N=2*(sum(T)-3)
        if N>=R:continue
        for p in T:
            if p==3:continue
            u,v=[x for x in T if x!=p]
            A=2*(u-1)
            B=(4 if p<v else 2)*(v-1)
            if (p,u,v)==(7,3,5):A=8
            for f in (0,2):
                for m in range(8,30):
                    s=F(m,32)
                    a,b=j(u,s),j(v,s)
                    H=dyadic(s,a,b)
                    h=R-4-m-a-b-A-B-2*(p-1)-f
                    if h<0:continue
                    U=2*s+F(1,100000)+(2+F(1,p*p))/H**2+(2-2*s)/u**4+expensive(p,f)+costt(u,A,h)+costt(v,B,h)+F(h,49)
                    cases[1+f//2].append((U,(p,u,v,m,h)))
        for delta in (0,2):
            for m in range(22 if delta else 30):
                s=F(m+4*delta,32)
                a,b,c=T
                if delta:
                    k=sum(i(p,s) for p in T)
                    Y=F(1,100000)+sum(F(1,16*p**4)+F(i(p,s)-1,4*p**4) for p in T)
                    extra=min(Y,(2-2*s)/a**4)
                    plus=8 if T==(3,5,7) else 0
                else:
                    b0=max(1,floor(12*s-7)+1)
                    j0=max(1,ceil(12*s-4))
                    B=[i(p,s) for p in T]
                    J=[j(p,s) for p in T]
                    k=min([sum(B)]+[J[v]+1+max(B[x] for x in range(3) if v!=x)
                               for v in range(3)]+[sum(J)-J[v]+1 for v in range(3)])
                    k0=ceil(F(sum(J),2))
                    extra=F(1,100000)+(2-2*s)/a**4
                    # If all J consist of even degrees and m>=26 we can count
                    # three odd positions explicitly.  Use the weaker estimate
                    # with k+3 positions only when no odd omission is assumed.
                    if m<26:k=min(k,k0)
                    plus=4 if T==(3,5,7) else 0
                h=R-1-delta-m-k-N-plus
                if not delta and m>=26:
                    h0=R-1-m-k0-3-N-plus
                    if h0>=0:
                        C0=sum(costt(p,2*(p-1),h0) for p in T)
                        if plus==4:C0+=threecost(8,h0)-threecost(4,h0)
                        U=2*s+C0+extra+F(3,256)+surplus(s,h0)
                        cases[3].append((U,(*T,m,h0,k0+3)))
                if h<0:continue
                C=sum(costt(p,2*(p-1),h) for p in T)
                if plus==4:C+=threecost(8,h)-threecost(4,h)
                if plus==8:C+=F(8,625)
                U=2*s+C+extra+surplus(s,h)
                cases[3+delta//2].append((U,(*T,m,h,k)))
    # U4, assigning nonsimple, simple absent, simple present to each prime >3
    for T in combinations(primes,4):
        if T[0]!=3:continue
        N=2*(sum(T)-4)
        if N>=R:continue
        for types in product(range(3),repeat=3):
            S=[p for p,t in zip(T[1:],types) if t]
            P=[p for p,t in zip(T[1:],types) if t==2]
            C=sum(expensive(p,t==2) if t else F(2*(p-1),p**4) for p,t in zip(T[1:],types))
            for delta in (0,2):
                if delta and len(S)>2:continue
                for m in range(24 if delta else 30):
                    s=F(m+4*delta,32)
                    L=[i(p,s) for p in T]
                    k=max(max(L),ceil(F(sum(L),3)),4 if len(S)==3 else 0)
                    if delta:k=max(k,3,ceil(F(sum(L),2)),7 if len(S)==2 else 0)
                    h=R-1-N-2*len(P)-m-k-delta
                    if h<0:continue
                    if T==(3,5,7,11) and (h<8 or (5 in P and h<12)):continue
                    if h<sum(2*(p-1) for p in S if p not in P):continue
                    W=F(k,100)
                    if delta:W=F(3,400)+F(k-3,100)
                    if delta and len(S)==2:W=F(3,400)+F(4,70**2)+F(k-7,100)
                    cost3=threecost(4,h)+F(h,36)
                    U=F(1,100000)+C+cost3+W+2*s
                    cases[5+delta//2].append((U,(T,S,P,m,h,k)))
    return cases

def test3(R):
    # In the last two rows 5 and 7 represent the smaller and larger prime.
    # L gives uniform bounds once those primes are nonsimple.
    a0=[]
    for z in range(14):
        h=10 if z>=11 else 0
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
    for m in range(1,21):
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


def test6(R):
    vals=[]
    for z in range(17):
        a=max(1,ceil(F(9*z,16)-1))
        b=max(1,ceil(F(10*z,16)-2))
        r=R-1-24-3*z-a-b
        if r>=0:
            y=F(1,1000)+F(24,50)+F(3*z,8)+F(a,324)+F(b,2500)+F(r,16)
            vals.append((y,(z,a,b,r)))
    return vals


def residue_check():
    # The final equation in the lemma on simultaneous sparse activity.
    from math import gcd
    L=25*7*3*gcd(*(p**60-1 for p in (3,5,7)))
    C={s*pow(3,k,L)%L for k in range(1,61) for s in (1,-1)}
    for i in range(3,63,2):
        a=pow(5,i,L)
        left={a*c%L for c in C}
        for j in range(3,63,2):
            b=pow(7,j,L)
            assert all((-1-s*a*b-b*c)%L not in left
                       for s in (1,-1) for c in C)
    print("Signed degree equation, no solution modulo",L)



"""Exact weight tests for square-free part three."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from functools import lru_cache

@lru_cache(None)
def possible_denominators(A,B,I,J):
    S = set()
    for a,b,i,j in product(range(A+1),range(B+1),
                            [0]+list(range(I,2*I)),[0]+list(range(J,2*J))):
        n=2**a*3**b*5**i*7**j
        if 5<=n<=120:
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

def sparse_final(R=77):
    Q=Counter()
    for m in (18,21):
      for k,j in [(8,3),(6,4)]:
        r=R-30-m-9-j
        for a in range(r+1):
          if F(m,9)+F(a,16)>=3:continue
          if F(m,9)+F(a,16)+F(29,1000)+F(r-a,36)+F(8-k,81)<3:continue
          for A,B,I,J in product(range(2 if k==8 else 5,8),range(2,7),
                                 range(2,6),range(2,5)):
            if A==B==2:continue
            H,N=2**A,3**B
            if A<7 and B<6:
                if J<4 and H*N*7**(2*J-1)%125 not in (1,124):continue
                if I<5 and H*N*5**(2*I-1)%343 not in (1,342):continue
            U=F(1,(H*N*125*343)**2)
            U+=F(2,(N*5**(2*I-1))**2)+F(2,(N*7**(2*J-1))**2)
            U+=F(k-6,(N*min(5**I,7**J))**2)
            U+=F(1,(H*3*5**I)**2)+F(j-3,(H*3*7**J)**2)
            U+=F(1,(3*25*343)**2)+F(1,(3*49*125)**2)
            t=3-F(m,9)-F(a,16)
            L=F(0)
            for weight,cut in [(F(2,(H*N)**2),A==7 or B==6),
                               (F(12,5**(2*I)),I==5),(F(18,7**(2*J)),J==4)]:
                t-=weight
                if cut:L+=weight
            if t+L<=0 or t>U+F(8-k,N*N)+F(r-a,36):continue
            items=possible_denominators(A,B,I,J)
            def run(rem,last,s,d,q):
                if s+L<=0 or rem<0 or rem+q<8-k:return
                if s<=U+F(rem,121**2):
                    Q[m,k,a]+=1
                    assert m==21
                    if a==9:
                        assert A>=5 and x==0 and d.count(6)>=3
                    elif a==10:
                        assert x==1 and A==7 and k==6
                    else:raise AssertionError(a)
                    return
                if rem==0:return
                for index in range(last,len(items)):
                    w,c,b,isf=items[index]
                    if w*rem/c+U<s:break
                    run(rem-c,index,s-w,d+b,q+isf)
            for x in range(a%3,a+1,3):
                if x and A==2:continue
                run(r-a+8-k-2*x,0,t-F(2*x,64),(),0)
    print("Interval endpoints",sorted(Q.items()))
    return Q



def next3(R):
 a0,a1,a2,a3,a4=test3(R)
 simple=[];odd=[];sparse=[]
 for value,(t,u,m,s,e,h) in a1:
    if e==0:
        if h<3*(t-1):continue
        value-=3*(t-1)*(F(1,16)-F(1,t*t))
    if not s and u==5:value-=F(12,25)-F(196,1000)
    if value>=3:
      assert (t,u,s,e)==(7,5,1,3)
      aa=1+m//3
      l=6 if m<15 else 9
      assert m>0 and h==R-1-aa-l-21-12-m
      if h<3:continue
      n=3+h%3
      b=F(3,7)+F(12,625)+F(1,10000)+F(1,525**2)+F(l-1,81**2)+F(aa,48**2)+F(m,9)
      value=b+F(h-n,16)+F(n,32)
      p=(-1-aa)%4
      if p>h:continue
      value=min(value,b+F(p,256)+F(h-p,16))
      if m==23 and value>=3:
         assert F(m,9)+F(3,7)+F(12,625)>3
         value-=F(12,625)-F(12,15625)
         value-=p*(F(1,256)-F(1,4096))
      if value>=3:
         assert (m,h,p)==(14,18,2)
         value=b+F(15,16)+F(2,256)+F(1,36)
    simple.append((value,(t,u,m,s,e,h)))
 for value,(m,V,l,k,j,h) in a4:
    if len(V)==3:
      r=h-h%3
      if k%3==0:r-=3
      if r<0:continue
      y=value-F(h-r,32)
      if y>=3:
       if m<15:
         assert k==4 and m in (13,14)
         assert value-F(3,16)+F(3,81)<3
         assert F(4,36**2)+F(1,10000)+F(1,81)<F(1,36)
         continue
       else:
         assert k in (6,8)
         for z in range(0,h+1,3):
           if value-F(z,16)+F(z,81)<3:continue
           if F(8-k+z,81)+F(1,500)>F(7,100):
              assert m==23 and z==6 and h==12
              assert F(23,9)+F(27,1000)+F(1,500)+F(6,81)+F(4,16)+F(2,32)<3
              assert 3-F(23,9)-F(6,16)<F(7,100)
         if m%3==0:assert m in (18,21)
         continue
      sparse.append((y,(m,V,k,j,h)))
      continue
    if 2 in V:
       if h<5:continue
       odd.append((value-F(5,16)+F(3,81)+F(2,300**2),(m,V,l,k,j,h)))

 for m in range(1,24):
  e=1+(m>=15)
  for case in range(3):
   k=2*e if case==0 else 3*e
   l=3*ceil(F(1+k,3))
   j=1+m//3
   y=2 if case==2 else 1
   if case==2:H,N=4,9
   elif case==1:H,N=32,81
   else:H,N=32,9
   h=R-30-l-m-j-y
   if h<0:continue
   cc=F(27,1000)+F(1,10**6)+e*F(2,1125**2)+F(k-2*e,(N*25)**2)+F(l-1-k,N*N)+F(j,(3*H)**2)+F(y,300**2)+F(m,9)
   x=h%3+(3 if H>=16 else 0)
   if x>h:continue
   bound=cc+F(h-x,16)+F(x,32)
   if bound>=3:
      assert (m,case,j,h)==(23,0,8,9)
      bound=cc+F(6,16)+F(3,32**2)
   odd.append((bound,(m,case,k,j,h)))
 return [a0,simple,[(x-F(164,1000),m) for x,m in a2],
          [(x-F(164,1000),m) for x,m in a3],odd,sparse]



from functools import lru_cache
@lru_cache(None)
def phase(n):
 if n<=6:return F(n,81)
 if n==7:return F(3,36)+F(1,144)+F(2,36**2)+F(1,108**2)
 if n==8:return F(10,81)
 if n==9:return F(5,36)+F(2,144)+F(2,1296)
 if n==10:return F(5,36)+F(4,144)+F(1,81)
 if n==11:return F(2,9)
 return F(n,49)
@lru_cache(None)
def at3(n):
 # primitive smaller phase; higher phases in triples
 U=[]
 for a in [0]+list(range(4,n+1)):
  if a==0:bu=0
  else:bu=min(2*phase(a//2),F(a,49))
  if a==n:U.append(bu)
  elif (n-a)%3==0 and n-a>=6 and n-a!=9:
    # upper bound every higher layer
    b=(n-a)//3
    assert b<=7
    Y=phase(b)
    U.append(bu+3*Y)
 return max(U)
def ex(n):return F(n,64) if n<=7 else F(n,49)
def refine2(R):
 limits=Counter();near=Counter();final=set()
 for k,row in enumerate(census(R)):
  for u,w in row:
    if u<2:continue
    limits[k]+=1
    if k in (5,6):
        T,S,P,m,h,jj=w
        if T==(3,5,7,13):
            assert h<=5
            continue
        assert T==(3,5,7,11)
        if 5 in P and 7 in P:
            assert h<14
            continue
        t=7 if 5 in P else 5
        assert t not in S and h<2*(T[T.index(t)+1]-1)
        assert u-2*(t-1)*(F(1,36)-F(1,t**4))<2
        continue
    if k==0:t,v,m,h=w
    if k==1:raise ArithmeticError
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
    assert new<24
    if new>=16:
      assert k==0 or T[-1]==7
      mix=F(4,49)+F(8,625)+F(16,200)+F(new-16,49)
      if k==2:mix+=F(2,49)+F(12,49)
      if k in (3,4):mix+=F(quota(T[-1]),T[-1]**4)
      if k in (3,4) and M<=27 and new>=17:mix+=F(1,36)-F(1,49)
      assert B+mix<2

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
        for n in range(min3,h2+5):
          if n<8 and n not in (4,6):continue
          if n<8 and k==2 and large==0 and not dbl5:continue
          b=h2+4-n
          for x in range(min(b,int(k>=3 and M<=27 and n>=8))+1):
             # Allow the extra p>=5 active positions at 1/64 if not too many
             vv0=at3(n) if n>=8 else F(n,81)
             t0=vv+vv0+F(x,36)+ex(b-x)
             value=B+t0
             if value<2:continue
             near[k,m]+=1
             if k==0:
                assert (m,n,b)==(29,8,4)
                assert value<2+F(38,10000)
                continue
             assert k==2 and not dbl5
             if large:
                assert (m,n,b)==(22,4,0)
                continue
             if m==28:continue
             assert 24<=m<=27 and (m!=24 or n<=10)
             final.add((m,n,h2+4))
 print("Initial exceptions",sorted(limits.items()))
 print("Short-list counts",sorted(near.items()))
 return final

from itertools import combinations_with_replacement as cwr
def fam(n):
    # yields tuples (lower,upper,denomlist)
    if n==0:
        yield 0,0,()
        return
    if n in (2,4,6):
        for v in cwr([9,27,81,243,729],n//2):
            l=sum(F(2,b*b) for b in v if b<729)
            yield l,l+F(2*v.count(729),729**2),v+v
    if n==5:
        for t in range(2,5):
            h=2**t
            for j in cwr(range(1,6),4):
                for d in range(1+(t==2),6):
                    v=tuple(h*3**i for i in j)+(h*3**d//2,)
                    U=sum(F(1,b*b) for b in v)
                    if U<F(6,1000):continue
                    L=sum(F(1,b*b) for b in v if b<h*243 and b!=h*243//2)
                    if L==U and (U/2).denominator%2==0:continue
                    yield L,U,v
    if n==6:
        # estimate for an even member when n=6 too small to matter
        yield 0,F(1,36)+F(1,144)+F(4,576),(-6,)

def active(n):
    for b in [0,2,4,5]:
        a=n-3*b
        if a<0 or 0<a<4:continue
        for x in [0] if a==0 else [2,4,5,6]:
            if a and x*2>a or a-x in (1,3):continue
            for (L,U,v),(l,u,w) in product(fam(x),fam(b)):
                yield 2*L+3*l,2*U+3*u,v,w

def small(I,c):
    d=set()
    for a,b,i,j in product(range(8),range(6),[0]+list(range(I,4)),range(2)):
        n=2**a*3**b*5**i*7**j
        if (8<=n or (n==6)) and n<=c:d.add(n)
    return sorted(d)
def floors(m,I,B=3):
    H=64
    while H<=2*5**I:H*=2
    while 2*3**B<=5**I:B+=1
    U=(2+F(1,49)+F(1,125**2))/H**2+(2-F(m,16))/min(3**B,5**(2*I-1))**2
    return U
def tries(m,r,n,I,c=120):
    ds=small(I,c)
    f=F(8,5**(2*I))
    T=2-F(m,16)-F(2,7)-f
    X=f if I>=5 else 0
    for L,U,v,w in active(n):
        if U+F(r-n,64)+floors(m,I)<T or L>=T+X:continue
        U0=floors(m,I)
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

def final2(final):
    counts=Counter()
    for m,n,r in sorted(final):
        for I in range(2,6):
            for _,_,_,v,w,d,j in tries(m,r,n,I):
                assert (m,I,w,j)==(27,2,(),0)
                if n==8:
                    assert d==(12,12) and v==(729,)*4
                    counts["tiny ternary weight"]+=1
                else:
                    assert n==10 and len(v)==5 and not d
                    if v.count(12)==1:
                        assert min(b for b in v if b!=12)>=162
                        counts["one twelve"]+=1
                    else:
                        assert v==(24,24,24,24,972)
                        counts["four twenty-fours"]+=1
    print("Final two-part interval counts",sorted(counts.items()))
    assert sorted(counts.values())==[1,1,15]

def main():
    if not __debug__:raise ValueError("run with assertions enabled")
    residue_check()
    final2(refine2(R))
    sparse_final(R)
    for name,cap,row in zip(["three primes","one simple prime","M3=3",
                           "M3>=9, 42 positions","sparse omissions","sparse first bound"],
                          ["3","3","2.98","2.98","3","3"],next3(R)):
        report("q=3, "+name,row,cap)
    report("q=6, three primes",test6(R),"5.26")
    print("All substitution checks passed.")

if __name__=="__main__":
    main()
