"""Lift the signed records of sq:full51777 and test their character moments."""
from itertools import combinations, combinations_with_replacement
from math import lcm
from math import gcd,prod
from itertools import product
from functools import cache
p=(2,3,5)
def vp(d,p):
 x=0
 while d%p==0:
  x+=1;d//=p
 return x
def L(n):
 return 32*27*5*gcd(*(b**n-1 for b in p))
def seeds(d,n):
 """Absolute powers at the original modulus, including both signs."""
 z=L(n)
 opts=[]
 for b in p:
    a=vp(z,b)
    assert pow(b,a+n,z)==pow(b,a,z)
    val=vp(d,b)
    opts.append([val] if val<a else range(a,n+a))
 c=gcd(d,119)
 checks=[{e:pow(b,e,z) for e in E} for b,E in zip(p,opts)]
 out=[]
 for i,j,k in product(*opts):
    v=(checks[0][i]*checks[1][j]*checks[2][k]*c)%z
    for h in (-1,1):
        if (v*h-d)%z==0:out.append((i,j,k,h*c))
 return out
A=((-595,-3808),(2295,-918),(4725,1512))
B=((-13125,-11340),(-85,1700),(9639,11424))
C=(-4131,-595,4725)
@cache
def mod(n):
 """Extend the common modulus by the largest admissible prime powers."""
 Q=[(u**n-1) for u in p]
 L=gcd(*Q);ex=[]
 for j,u in enumerate(p):
    a=min(vp(Q[i],u) for i in range(3) if i!=j)
    L*=u**a;ex.append(a)
 return L,ex
def value(t,m):
 return prod(pow(u,k,m)for u,k in zip(p,t))*t[3]%m
def ext(x,n,m,first):
 assert m%n==0
 N=L(n) if first else mod(n)[0];M,T=mod(m);S=[vp(N,t) for t in p] if first else mod(n)[1]
 assert M%N==0 and m%n==0
 ranges=[[k] if k<lo else range(k,m+hi,n) for lo,hi,k in zip(S,T,x)]
 out=[(*r,x[3]) for r in product(*ranges)]
 assert all(value(t,N)==value(x,N) for t in out)
 return out
def lift(T,n,m,first,four):
 M,_=mod(m)
 res=set()
 for U in T:
    options=[ext(x,n,m,first) for x in U]
    if four:
       DS=[]
       for i in range(3):
          data={}
          for x,y in product(*options[2*i:2*i+2]):
             key=(value(x,M)-value(y,M))%M
             data.setdefault(key,[]).append((x,y))
          DS.append(data)
       for k in set.intersection(*(set(d)for d in DS)):
          for R in product(*(d[k] for d in DS)):
             if (1+sum(value(x,M) for x,y in R)-2*k)%M==0:
                 res.add(sum(R,()))
    else:
       for R in product(*options):
          if (1+sum(value(x,M) for x in R))%M==0:res.add(R)
 return res

PAIR=tuple(combinations(range(3),2))


def candidates(triple):
    d=tuple(map(abs,triple))
    rng=[range(1,gcd(d[i],d[j])) for i,j in PAIR]
    for u in product(*rng):
        # Q[X][0] is the vacuum character, Q[X][1+Z] = S_XZ / d_Z.
        Q=[[x,0,0,0] for x in d]
        for (i,j),e in zip(PAIR,u):
            g=gcd(d[i],d[j])
            Q[i][1+j]=(d[i]//g)*(g-2*e)
            Q[j][1+i]=(d[j]//g)*(g-2*e)
        for i,row in enumerate(Q):
            rem=-sum(a*x for a,x in zip((1,*triple),row))
            # The diagonal coordinate is still zero.
            value,r=divmod(rem,triple[i])
            if r or not -d[i]<value<d[i] or value%2!=d[i]%2:break
            row[1+i]=value
        else:
            assert not any(moments(triple,Q,1))
            yield tuple(tuple(row) for row in Q)


def moments(triple,Q,k):
    for columns in combinations_with_replacement(Q,k):
        yield sum(a*prod(z) for a,*z in zip((1,*triple),*columns))



def verify():
    stats=[]
    for K,four,T in ((sum(A,()),True,(-595,-918,1512)),
                      (sum(B,()),True,(-85,-11340,11424)),(C,False,C)):
        n=288 if four else 576
        rows=set(product(*(seeds(d,n) for d in K)))
        counts=[len(rows)]
        for i,m in enumerate((1440,4320,12960) if four else (2880,8640,25920,77760)):
            rows=lift(rows,n,m,i==0,four)
            counts.append(len(rows))
            n=m
        r,=rows
        M,S=mod(n)
        assert tuple(prod(u**a for u,a in zip(p,t))*t[3] for t in r)==K
        missing=[i for i,t in enumerate(r) if any(a>=b for a,b in zip(t,S))]
        if four:
            assert len({i//2 for i in missing})==len(missing)<3
            assert len({u-v for u,v in zip(K[::2],K[1::2])})==1
            assert 1+sum(K[::2])==2*(K[0]-K[1])
        else:
            assert len(missing)<=1 and sum(K)==-1
        assert sum(T)==-1
        H=lcm(8,9,5,7,17,*K)*(1 if four else 2)
        linear=list(candidates(T))
        quadratic=[Q for Q in linear if all(x>=0 and x%H==0 for x in moments(T,Q,2))]
        print('Signed list',K,'lifts',counts,'thresholds',S,'unfixed',missing,
              'triple',T,'modulus',H,'linear',len(linear),'quadratic',len(quadratic))
        stats.append((counts,H,len(linear),len(quadratic)))
    assert stats==[([64,4,1,1],2570400,1444,0),
                  ([8,2,2,1],192780000,0,0),
                  ([16,4,1,1,1],11566800,1672,0)]

if __name__=='__main__':verify()
