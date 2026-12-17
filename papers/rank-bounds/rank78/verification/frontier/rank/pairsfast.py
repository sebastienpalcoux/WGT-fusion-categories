from itertools import product
def project(p,q,T,j,N,A,B,c):
    assert all(pow(p,2*A,x)==1 for x in (q,T))
    assert all(pow(q,2*B,x)==1 for x in (p,T))
    assert all(pow(y,N,x)==1 for x in (p,q,T) for y in (2,3))
    X=[]
    for a,b,h,k in product(range(N),range(N),range(A),range(B)):
        P=p**(2*h+1)
        Q=q**(2*k+1)
        v=2**a*3**b
        x=j*v*P*Q%T
        if x!=1 and x!=T-1:continue
        s=1 if x==1 else -1
        if (c*v*T*Q-s)%p==0 and (v*T*P-s)%q==0:X.append((a,b,h,k,s))
    return X
def low(p,q,T,j,X,N,A,B,limit):
    seen={}
    for a,b,h,k,s in X:
        seen.setdefault((a,b),set()).add((h,k,s))
    count=0
    best=[]
    for a,b in product(range(3,limit),range(2,limit)):
        if (a%N,b%N) not in seen:continue
        U=2**a*3**b*T
        for h,k,s in seen[a%N,b%N]:
            for u,v,x,y,R,S in ((p,q,h,k,A,B),(q,p,k,h,B,A)):
                W=u**(2*(x or R)+1)
                while W<=2*U+1:
                    Y=v**(2*(y or S)+1)
                    while (U*W-s)%Y==0:
                        count+=1
                        if (U*Y-s)%W==0 and (j*(U//T)*W*Y-s)%T==0:
                            best.append((a,b,W,Y))
                        Y*=v**(2*S)
                    W*=u**(2*R)
    return count,best

def verify():
    for p,q,T,j,N,A,B in ((7,17,5,1,48,8,6),(5,13,7,1,12,6,2),(5,13,7,2,12,6,2)):
        X=project(p,q,T,j,N,A,B,1)
        assert len(X)==(576 if q==17 else 12)
        assert all(a%2==b%2==0 and s==1 for a,b,h,k,s in X)
        if p==5:
            C=project(p,q,T,j,N,A,B,2)
            assert len(C)==12 and all(a%2==0 for a,b,h,k,s in C)
        Z,Y=low(p,q,T,j,X,N,A,B,111)
        assert not Y
        print("Single sparse pair",p,q,T,j,"classes",len(X),"tests",Z,"survivors",len(Y))

if __name__=="__main__":verify()
