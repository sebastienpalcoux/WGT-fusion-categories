"""Read the signed records from status.cpp.
Each line gives kind, omissions, lambda_3, cost, required and allowed
spectra at 5 and at 7, gcds with 35 for J_+ r_A, J_- r_A, J_+ ell,
J_- ell, block number, A as a binary mask, neutral count, ell entries.
"""
from collections import Counter, defaultdict
from itertools import product
from math import gcd
from rank8 import projected
from shapelist import records

def zero_at_seven():
    # Singleton test for S_7.
    for d in (20,40,80,100,200,400):
        for k,b,j in product(range(-2,9),range(-2,9),range(-6,7)):
            if k%3==0 or (b-k)%3 or (j-k*d)%3:continue
            if (k-3)**2+j*j>34 or (b-3)**2+j*j>36:continue
            det=(9-k)*(9-b)-j*j
            if det<0 or (3+k)*(3+b)<j*j:continue
            if (9-k-d*j)%7 or (d*(9-b)-j)%7:continue
            if ((9-k)-2*j*d+d*d*(9-b))%49:continue
            if det==0 and ((j+(9-k)*d)//gcd(j,9-k))%9:continue
            raise AssertionError((d,k,b,j))

def high():
    # At a ternary high coordinate i of degree 4h, the correction to
    # ell is supported on P meeting its ternary block. Record also the
    # singleton restriction used when computing b = K_3 d_P.
    values=defaultdict(set)
    for kind,a,Q,O,R,U in projected():
        for i,x in enumerate(a):
            if i in R or x%4 or x%16==0:continue
            h=3*abs(x)//4
            for p in (5,7):
                if any(a[j]%p for j in R):
                    assert h in (3,6) or h%(35//p)==0
            if x%8!=4:continue
            b=(9*U[i]*(1 if x>0 else -1))%35
            if not b:continue
            if kind[0]=='9' and any(a[j]%8==4 for j in R):
                other=[3*abs(a[j])//4 for j in range(len(a))
                       if j not in R and j!=i and a[j]%8==4]
            else:
                other=[0]
            for t in other:
                values[h].add((b,t,kind,tuple(a),R,i))
    return values

def compatible(row,a,b):
    r5,a5,r7,a7=row[4:8]
    return not (r5&~a or r7&~b or a&~a5 or b&~a7)

def grouped():
    status=(1,2,3,5,6,7)
    tables=defaultdict(list)
    for line in open('status.out'):
        row=tuple(map(int,line.split()))
        for a in status:
            if row[4]&~a or a&~row[5]:continue
            for b in status:
                if compatible(row,a,b):
                    tables[a,b,row[2]].append(row)
    return tables

def minima(L):
    return tuple(min((r[3]for r in L if r[1]==h),default=1000)
                 for h in (1,2,3))

def test(tables):
    viable=set()
    rank8=set()
    for key,L in sorted(tables.items()):
        a,b,l=key
        if a==b==1:continue
        u,v,w=minima(L)
        if min(u+v,w)>34:continue
        if any(row[0] in (14,16) for row in L):
            rank8.add(key)
        M=[row for row in L if row[0] not in (14,16)]
        u,v,w=minima(M)
        print('profiles',key,len(L),'without rank eight',len(M),
              'costs',*(x if x<1000 else '-' for x in (u,v,w)))
        if min(u+v,w)>34:continue
        viable.add(key)
        assert w==1000
        for row in M:
            k,h,l,c,_,_,_,_,op,on,xp,xn,i,m,n,*z=row
            if (a,b)==(3,1):
                assert op%7==0 and (op%5==0 or xp%5==0)
                if h==2 and xp==35:
                    assert k==1 and c==25 and n==1
            if (a,b)==(3,2):
                assert on==35 and c>=17
                if xn==35:assert c==25
            if (a,b)==(2,2):
                if l!=1:
                    assert k==30
                elif on!=35:
                    assert k==18 and m.bit_count()==3 and sum(z)==0
                    assert c in (6,24)
    assert rank8=={(a,b,1)for a,b in
                [(1,3),(3,1),(3,3),(1,5),(5,1),(5,5)]}
    assert viable=={(3,1,1),(3,2,1),(2,2,0),(2,2,1),(2,2,2)}

def anti(tables,values):
    blocks=[None]+list(records())
    counts=Counter()
    for l in (0,2):
        for row in tables[2,2,l]:
            k,h,l,c,_,_,_,_,op,on,xp,xn,i,m,n,*z=row
            k0,n0,r,B=blocks[i]
            assert k==k0==30 and n==n0==10
            for sign in (-1,1):
                ell=[sign*u for u in z]
                opts=[]
                for j in range(n):
                    others={abs(r[u]) for u in range(n) if u!=j}
                    choices={ell[j]%35}
                    for b,t,*_ in values[abs(r[j])]:
                        if t==0 or t in others:
                            choices.add((b if r[j]>0 else -b)%35)
                    opts.append(sorted(choices))
                for w in product(*opts):
                    if any((sum(a*b for a,b in zip(v,w))+2*x)%35
                           for v,x in zip(B,w)):continue
                    I=[j for j in range(n) if r[j]%3==0]
                    assert len(I)==1
                    j=I[0]
                    H=abs(r[j])
                    delta=1 if r[j]>0 else -1
                    b=delta*w[j]%35
                    a=delta*sum(s*t for s,t in zip(B[j],ell))
                    assert (H,b,a) in {(105,34,3),(735,34,3),
                                        (525,1,-3),(3675,1,-3)}
                    q=7 if h==1 else 5
                    assert all(r[u]%q==0 for u in range(n) if m>>u&1)
                    counts[l,h]+=1
                    for u,t,kind,d,R,g in values[H]:
                        if u!=b or t:continue
                        assert kind=='6.4' and sorted(abs(d[j]) for j in R)==[10,14]
                        assert [abs(x) for j,x in enumerate(d)
                                if j!=g and j not in R]==[4]
    print('negative corrections',sorted(counts.items()))

if __name__=='__main__':
    zero_at_seven()
    values=high()
    tables=grouped()
    test(tables)
    anti(tables,values)
