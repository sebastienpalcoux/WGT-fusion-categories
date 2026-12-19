"""Arithmetic in the Fi22 character-ring argument, Python 3.11 or newer.

Only integer arithmetic is used. The input orders, signs, and degree
bounds are from the ordinary GAP table Fi22 as detailed in the paper.
There is no enumeration of fusion rules, associators, or modular data.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement as pairs, product
from math import gcd, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

factors = {2:17,3:9,5:2,7:1,11:1,13:1}
D = prod(q**e for q,e in factors.items())
P = {11:D//22, 13:D//13, 7:D//42}
assert D==64561751654400

def sign(x):
    return 1 if x>0 else -1

def rem(x,p):
    return (x+p//2)%p-p//2

def part(x,q):
    v=1
    while x%q==0:
        x//=q
        v*=q
    return v

def terms(p,r,pos,neg):
    F = [(q,e) for q,e in factors.items() if q!=p]
    R = []
    for t in product(*(range(e+1) for q,e in F)):
        if sum(i!=0 for i in t)<2:
            continue
        d = prod(q**i for (q,e),i in zip(F,t))
        if P[p]*r%d:
            continue
        for x in (d,-d):
            if x%p==r and (x>=pos or x<=-neg):
                R.append(x)
    return sorted(R)

@cache
def compatible(p,x,y):
    a = p*(13 if p==11 and x%13 and y%13 else 1)
    return 2*gcd(x,y)>a

@cache
def sums(p,T):
    B=defaultdict(list)
    for x,y in pairs(T,2):
        if compatible(p,x,y):
            B[x+y].append((x,y))
    return B

def four(p,T,target,others):
    # Split a sorted quadruple after the second term.
    B=sums(p,tuple(T))
    def ok(x,y):
        return compatible(p,x,y)
    for i,rows in B.items():
        j=target-i
        if j<i or j not in B:
            continue
        for u,v in rows:
            for x,y in B[j]:
                if (v<=x and all(ok(h,k) for h in (u,v) for k in (x,y)) and
                    all(ok(h,k) for h in (u,v,x,y) for k in others)):
                    yield u,v,x,y

def eleven():
    C=terms(11,1,1360800,13650)
    Z=terms(11,5,582400,582400+1360800)
    # Remove the extra factor r allowed by terms() for a special degree.
    Z=[z for z in Z if P[11]%z==0]
    A=[(z,T) for z in Z for T in four(11,C,z-1,(z,))]
    print("Eleven",len(C),len(Z),A)
    assert len(A)==3
    for z,T in A:
        if (abs(z)%13==2 and abs(z)<2*277200 or
            any(abs(x)%13==2 and abs(x)<2*277200 or
                abs(rem(abs(x),13))==3 for x in T)):
            continue
        yield z,T

def thirteen():
    # -1360800 is already specified. The b=1 possibility would give
    # 3*z = 1-1360800. At b=0 the remaining norm is four.
    assert (1-1360800)%3
    C=terms(13,1,277200,3080)
    W=set(terms(13,2,2*277200,2*3080))
    Z=terms(13,6,138600+3080,138600)
    for z in Z:
        if not compatible(13,z,1360800):
            continue
        t=z-1+1360800
        if not t%2 and t//2 in W and all(compatible(13,t//2,y) for y in (z,1360800)):
            yield z,(-1360800,t//2)
        for V in four(13,C,t,(z,1360800)):
            yield z,(-1360800,)+V

def forced(S,m):
    # Intersect all admissible principal subsums.
    R=[(S[0],{0})]
    for i,x in enumerate(S[1:],1):
        if x%m:
            R.extend([(v+x,J|{i}) for v,J in R])
    assert sum(S)==0
    return set.intersection(*(J for v,J in R if not v%m))

def labels(p,z,T):
    # A special pair is represented once since b=0.
    V=([-z] if z else [])+[x*rem(x,p) for x in T]
    J={q:forced([1]+V,part(P[p],q)) for q in factors if q!=p}
    d=([abs(z)] if z else [])+list(map(abs,T))
    return [(x,{p}|{q for q in J if i+1 in J[q]},
             (i>0 or not z) and d.count(x)==1)
             for i,x in enumerate(d)]

def gcd_test(R):
    # The test is only used when one label is Galois fixed.
    for (x,A,f),(y,B,g) in combinations(R,2):
        if not (f or g):
            continue
        L=prod(q for q in A|B
               if (q in A and part(x,q)>=part(y,q)) or
                  (q in B and part(y,q)>=part(x,q)))
        if L>=2*gcd(x,y):
            return False
    return True

def at_seven(z,T):
    # Intersect the list at 13 with the one at 7, where the label
    # of degree 2555904 is already present. It uses norm one.
    d=(abs(z),)+tuple(map(abs,T))
    w=(-sign(z),)+tuple(rem(abs(x),13) for x in T)
    for v in product(*((0,rem(x,7)) if x%7 else (0,) for x in d)):
        if 2*v[0]**2+sum(t*t for t in v[1:])>5:
            continue
        if sum(t*b for t,b in zip(v,w))!=-1:
            continue
        if any((t*P[7])%x for t,x in zip(v,d)):
            continue
        yield tuple(t*x for t,x in zip((v[0],)+v,(d[0],)+d) if t)

def seven(A):
    assert A in [(-1013760,)*2,(-19464192,)*2,(-15206400,)]
    old=(2555904,)+A
    t=-1-sum(old)
    assert t%2
    # Remaining norm three or four. A single weight two would
    # give an even sum. All remaining terms are multiples of 13.
    C=[x for x in terms(7,1,78,114400) if x%13==0 and
       all(compatible(7,x,u) for u in old)]
    if len(A)==1:
        for V in four(7,C,t,old):
            yield old+V
    else:
        U=set(C)
        for x,y in pairs(C,2):
            z=t-x-y
            if y<=z and z in U and all(compatible(7,i,j)
                                        for i,j in combinations((x,y,z),2)):
                yield old+(x,y,z)

def main():
    [(Z,V)]=list(eleven())
    assert Z==582400 and V==(-2555904,-13650,1360800,1791153)
    E=labels(11,Z,V)
    assert all(x%7==0 for x,A,f in E if x!=2555904)
    assert all(x%13==0 for x,A,f in E if x!=1360800)
    assert rem(2555904,7)==1 and rem(1360800,13)==-1
    assert P[7]%2555904==0
    for x,A,f in E:
        if x==2555904:
            assert f
            A.add(7)
    counts=Counter()
    U=[]
    for z,T in thirteen():
        counts["degree"]+=1
        R=labels(13,z,T)
        assert set(x for x,A,f in R)&set(x for x,A,f in E)=={1360800}
        # Assign the specified occurrence to the first position.
        assert T[0]==-1360800
        B=next(A for x,A,f in E if x==1360800)
        R[1][1].update(B)
        R[1]=(1360800,R[1][1],True)
        if not gcd_test(R+[a for a in E if a[0]!=1360800]):
            continue
        counts["block"]+=1
        for A in at_seven(z,T):
            counts["at seven"]+=1
            U.append(A)
    print("Thirteen",counts,U)
    assert sorted(U)==[(-19464192,)*2,(-15206400,),(-1013760,)*2]
    for A in U:
        N=0
        keep=[]
        for W in seven(A):
            N+=1
            R=labels(7,0,W)
            assert W[0]==2555904 and W.count(2555904)==1
            R[0][1].update(next(B for x,B,f in E if x==2555904))
            if gcd_test(R):
                keep.append(W)
        print("Seven",A,N,keep)
        assert (not keep if len(A)==2 else
                sorted(keep)==[(2555904,-15206400,715,133120,386100,12130560),
                               (2555904,-15206400,5720,1737450,3088800,7818525)])
if __name__=="__main__":
    main()


