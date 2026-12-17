from itertools import product,combinations
from collections import defaultdict
from math import gcd,prod
def centered(x,p):return (x+p//2)%p-p//2
def verify_n(n):
    H=[2+(n&-n).bit_length()-1,1]
    v=n
    while v%3==0:H[1]+=1;v//=3
    L=2**H[0]*3**H[1]*gcd(2**n-1,3**n-1)
    assert L%1001==0
    assert pow(2,H[0]+n,L)==pow(2,H[0],L)
    assert pow(3,H[1]+n,L)==pow(3,H[1],L)
    choices=[[],[],[]]
    for a,b,c in product(range(H[0]+n),range(H[1]+n),(1,11,13,143)):
        d=2**a*3**b*c
        k,h,l=[centered(-d,p) for p in (7,11,13)]
        if abs(k)>2 or abs(h)>2 or abs(l)>3:continue
        if any(2*d<=p*max(2**a,3**b,gcd(c,11),gcd(c,13)) for p in (7,11,13) if d%p):continue
        choices[abs(k)].append((k*d%L,k,h,l,a,b,c))
    table=defaultdict(list)
    for t in choices[2]:table[t[0]].append(t)
    rows=[]
    for x in choices[1]:
        for y in choices[1]:
            if x>=y:continue
            need=(1-x[0]-y[0])%L
            if need not in table:continue
            for z in table[need]:
                l=[x,y,z]
                if min(t[4] for t in l)>0 or min(t[5] for t in l)>0 or gcd(*(t[6] for t in l))>1:continue
                if any(sum(t[1]*t[i] for t in l)!=-1 or sum(t[i]**2 for t in l)>2*i+6 for i in (2,3)):continue
                bad=False
                for a,b in combinations(l,2):
                    h=min(a[4],b[4]);g=min(a[5],b[5])
                    if h>=H[0] or g>=H[1]:continue
                    d=2**h*3**g*gcd(a[6],b[6])
                    if 2*d<=7*prod(p for p in (11,13) if a[6]*b[6]%p):bad=True
                if not bad:rows.append(tuple(t[4:] for t in l))
    assert (len(choices[1]),len(choices[2]),len(rows))==(2752,2722,3)
    print(n,H,len(choices[1]),len(choices[2]),len(rows))
    return rows,H

def lift(rows,H,n):
    U=[2+(n&-n).bit_length()-1,1]
    v=n
    while v%3==0:U[1]+=1;v//=3
    L=2**U[0]*3**U[1]*gcd(2**n-1,3**n-1)
    assert L%1001==0
    assert all(pow(p,h+n,L)==pow(p,h,L) for p,h in zip((2,3),U))
    out=[]
    def extend(t):
        return product(*[[v] if v<h else range(v,n+u,n//3) for v,h,u in zip(t,H,U)], [t[2]])
    for row in rows:
        for l in product(*(extend(t) for t in row)):
            D=[2**a*3**b*c for a,b,c in l]
            if sum(d*centered(-d,7) for d in D)%L==1:out.append(l)
    assert len(out)==3
    print('lift',n,U,len(out))
    return out,U

def verify():
    exponents=[]
    for a,b,s in product(range(2,62),range(2,62),(-1,1)):
        M=2**a*3**b*1001
        if all((M//p+s)%p==0 for p in (7,11,13)):
            exponents.append((a,b,s))
    assert len(exponents)==10
    assert all(s==-1 and b>=7 and (a>=26 or b>=25) for a,b,s in exponents)
    print('Exponent representatives',exponents)
    R,H=verify_n(60)
    for n in [180,540]:R,H=lift(R,H,n)
    assert H==[4,4]
    assert set(R)=={
        ((3,2,11),(0,3,13),(2,0,143)),
        ((537,5,11),(0,3,13),(536,0,143)),
        ((543,2,11),(0,3,13),(542,0,143))}
    assert -351%64!=1
    T=(-792,-351,1144)
    assert all(t%7 in (6,3) for t in T)
    assert sum(T)==1 and all(sum(t*m for t,m in zip(T,M))!=1 for M in product(range(2),repeat=3) if min(M)==0)
    assert sum(map(abs,T))<3**8
    assert [M for M in product(range(2),repeat=3) if sum(t*m for t,m in zip(T,M))%3**7==1]==[(1,1,1)]
    assert 2*gcd(T[0],T[1])<=21
    print('Three proper degrees excluded.')

if __name__=='__main__':verify()
