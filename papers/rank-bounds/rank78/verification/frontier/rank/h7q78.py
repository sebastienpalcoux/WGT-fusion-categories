"""Additional seven-packet intersections with two or three other packet primes."""
from mixtriple77 import modulus,supports,exact,pair_test,centered,PAIRS
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, lcm, prod

def compatible(P,Q,j,row,H,L):
    for p in Q+((17,) if P[2]==17 else ()):
        if L%p:continue
        s=0;w=0
        for r,m in zip(row,(j,1,1)):
            d=r[3]*prod(pow(q,e,7*p) for q,e in zip(P,r))
            k=centered(-j*d,7);c=centered(-d,p)
            s+=m*k*c
            w+=m*c*c
        if s!=-j or w>p-1:return False
    return all(pair_test(P,Q,x,y,H) for x,y in combinations(row,2))
def stage(P,Q,j,n,prev):
    L,H=modulus(P,n)
    if prev is None:
        inputs=supports(Q)
    else:
        old,inputs=prev
        R,G=modulus(P,old)
        assert n%old==0 and L%R==0 and all(g<=h for g,h in zip(G,H))

    @lru_cache(None)
    def power(p,i):
        return pow(p,i,L)

    @lru_cache(None)
    def terms(seed,scale):
        if prev is None:
            f=prod(q for i,q in enumerate(Q) if seed&(8<<i))
            ranges=[range(1,n+h) if seed&(1<<i) else [0] for i,h in enumerate(H)]
        else:
            f=seed[-1]
            ranges=[[a] if a<g else range(a,n+h,old) for a,g,h in zip(seed,G,H)]
        out=defaultdict(list)
        for a,b,c in product(*ranges):
            if P[2]==17 and c>1:continue
            d=f*power(2,a)*power(3,b)*power(P[2],c)%L
            if any(L%p==0 and abs(centered(d,p))>(1 if p==5 else 2 if p==11 else 3) for p in Q):
                continue
            k=centered(-j*d,7)
            if abs(k)!=(scale if j==1 else 3-scale):
                continue
            m=j if scale==2 else 1
            assert m*k%j==0
            out[(m*k//j)*d%L].append((a,b,c,f))
        return out

    survivors=set()
    for s in inputs:
        T=[terms(x,r) for x,r in zip(s,(2,1,1))]
        a,b,c=sorted(range(3),key=lambda i:len(T[i]))
        vals=[0]*3
        for x,y in product(T[a],T[b]):
            z=(1-x-y)%L
            if z not in T[c]:
                continue
            vals[a],vals[b],vals[c]=x,y,z
            for row in product(*(t[v] for t,v in zip(T,vals))):
                if compatible(P,Q,j,row,H,L):
                    survivors.add(row)
    terms.cache_clear()
    power.cache_clear()
    return n,survivors


def moments(Q,j,D):
    mult=(j,1,1)
    H=[m*centered(-j*d,7)//j for m,d in zip(mult,D)]
    J=[m*d for m,d in zip(mult,D)]
    A=[h*d for h,d in zip(H,D)]
    assert sum(A)==1
    B=lcm(*(d//gcd(d,h) for d,h in zip(D,H)),prod(Q)*36)
    choices=[]
    for a,b in PAIRS:
        g=gcd(D[a],D[b])
        r=prod(p for p in Q if D[a]%p and D[b]%p)
        choices.append(range(r,(2*g-1)//7+1,r))
    for V in product(*choices):
        W=[[0]*3 for i in range(3)]
        for (a,b),v in zip(PAIRS,V):
            g=gcd(D[a],D[b])
            W[a][b]=J[a]//g*v
            W[b][a]=J[b]//g*v
        for a in range(3):
            z=-sum(c*t for c,t in zip(A,W[a]))
            if z%A[a] or not 0<7*(z//A[a])<2*J[a]:
                break
            W[a][a]=z//A[a]
        else:
            R=0
            for length in (2,3):
                for I in combinations_with_replacement(range(3),length):
                    d=prod(J[z] for z in I)
                    C=d-sum(c*prod(J[z]-7*W[z][i] for z in I)
                            for i,c in enumerate(A))
                    if C%(49*B) or not 0<=7*j*C<=49*d:
                        break
                    R=gcd(R,C//49)
                else:
                    yield length,B,R
                    continue
                break


def solve(p,Q,j,periods):
    P=2,3,p
    out=None
    counts=[]
    for n in periods:
        out=stage(P,Q,j,n,out)
        counts.append(len(out[1]))
    L,H=modulus(P,n)
    def deficient(x):
        return x[2]%2==0 or x[2]<min(H[2],3)
    A=sorted(row for row in out[1] if p==17 or
          all(not deficient(x) or not deficient(y) or pair_test(P,Q,x,y,H,p) for x,y in combinations(row,2)))
    print(P,Q,j,counts,'thresholds',H,'remaining',len(A))
    print('  ',A)
    return A

def verify():
    K=(12,60,180,540,1620,3240,6480)
    P=(2,3,17)
    A=solve(17,(5,11),2,(60,120,240,720,2160,6480,12960))
    H=modulus(P,12960)[1]
    assert H==(7,5,1)
    records=set()
    for row in A:
        D=[17**c*z*2**a*3**b if a<H[0] and b<H[1] else 0 for a,b,c,z in row]
        if not all(D):
            assert D==[935,0,3366] and row[1][0]==1
            D[1]=2430
            assert (centered(-2*D[1],7)==centered(-2*5*2*pow(3,row[1][1],7),7))
        records.add(tuple(D))
    assert records=={(935,2430,3366),(935,120,1056),(6885,3366,3520),(4896,3520,8415)}
    for D in sorted(records):
        print('Product test',D)
        assert not list(moments((5,11,17),2,D))
    assert solve(11,(5,),2,K+(71280,))==[
        ((1,1,71281,1),(3,1,0,5),(0,0,71281,5))]
    assert solve(11,(5,13),2,K+(71280,))==[
        ((2,3,71281,5),(9,0,0,13),(0,0,71281,65))]
    assert modulus((2,3,11),71280)[1]==(6,5,2)
    assert 2*max(6,5,4,13)<7*11
    assert 11**3>121
    assert [centered(-2*u,7) for u in (540*11,13*2**9,65*11)]==[-1,2,-2]
    assert [a for a in range(1210) if (13*pow(2,a,1331)-1)%1331==0]==[9]
    assert [a for a in range(256) if (605*pow(11,a,1024)+1)%1024==0]==[129]
    assert pow(11,256,1024)==1
    S={13*pow(2,9+1210*i,769)%769 for i in range(768)}
    T={(1+605*pow(11,129+256*i,769))%769 for i in range(768)}
    assert pow(2,768,769)==pow(11,768,769)==1
    assert not S&T
    print('Residues at 769',len(S),len(T),len(S&T))
    assert solve(13,(5,),1,K+(84240,))==[]
    assert solve(13,(5,11),1,K+(84240,))==[
        ((1,9,0,55),(0,10,1,5),(1,0,5,11))]
    assert modulus((2,3,13),84240)[1]==(6,5,2)
    assert [centered(-u,7) for u in (110*3**9,65*3**10,22*13**5)]==[-2,-1,1]
    assert 415*7>22*130
    print('All checks passed.')

if __name__=='__main__':
    verify()
