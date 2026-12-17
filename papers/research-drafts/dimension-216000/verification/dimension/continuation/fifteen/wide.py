"""Three odd positions with a degree 108, arbitrary fifth exponent.
Exact integer arithmetic. Rows are signed as in the proof. The partner
columns for a doubled orbit may be chosen independently in this relaxation.
"""
from itertools import product
from collections import Counter

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def triples():
    odds=[s*3**i*5**j for s in (1,-1) for i in (1,2,3) for j in range(1,9)]
    return (d for d in product(odds,repeat=3) if any(z%125 for z in d))

def fpart(x):
    p=1
    while x%(p*5)==0:p*=5
    return p
def test5(J,FY,GY):
    b=[145*sum(f)+430*sum(g) for f,g in zip(zip(*FY),zip(*GY))]
    for i,y in enumerate(J):
        p=fpart(y)
        other=[v for v in J if v%9==0 and v%p]
        if not any((b[i]+dot(z,other))%p==0 for z in product(range(-12,13),repeat=len(other))):
            return False
    return True
def search():
    stats=Counter()
    for m,n in ((1,1),(1,2),(1,3),(3,1)):
        FY=((1,1,1),(-1,1,-1),(-1,-1,1))[:m]
        GY=((-1,1,1),(1,-1,1),(1,1,-1))[:n]
        kw=[sum(a)-2*sum(b) for a,b in zip(zip(*FY),zip(*GY))]
        for s in (1,-1):
            a=4+s*(m+2*n-12)
            c=a-8+144*s*m-432*s*n
            assert (a-4)**2+20*m+32*n+dot(kw,kw)==144
            for J in triples():
                FR=[]
                for f in FY:
                    l=dot(f,J)+s+36*(s-1)
                    FR.append([2*d*5**i for i in range(1,12) for d in (1,-1) if (l+4*d*5**i)%288==0])
                if not all(FR):continue
                stats[m,n,s,1]+=1
                GR=[]
                for g in GY:
                    l=dot(g,J)-s-108*(s+1)
                    opts=[]
                    for i,rsgn in product(range(1,12),(1,-1)):
                        r=4*rsgn*5**i
                        if (l+2*r)%864:continue
                        if any((215+2*(e-1)*r+dot(b,J))%(8*r)==0 for b in product((-1,1),repeat=3) for e in (0,1)):
                            opts.append(r)
                    GR.append(opts)
                if not all(GR):continue
                stats[m,n,s,2]+=1
                if not test5(J,FY,GY):continue
                stats[m,n,s,3]+=1
                for R in product(*FR,*GR):
                    if (c+dot(kw,J)+2*sum(R[:m])-4*sum(R[m:]))%128:continue
                    stats[m,n,s,4]+=1
                    # The nonzero transport sum at each partner has a degree-dependent bound.
                    print("After vacuum",m,n,s,J,R)
                    if any(fpart(r)>860+12*sum(abs(y) for y in J) for r in R):continue
                    stats[m,n,s,5]+=1
                    yield m,n,s,J,R
    print("m n sign   F    F,G   odd transport   vacuum   all")
    for m,n in ((1,1),(1,2),(1,3),(3,1)):
        for s in (1,-1):
            print(m,n,s,*(stats[m,n,s,k] for k in range(1,6)))
    assert (sum(x for (*_,k),x in stats.items() if k==4))==2
if __name__=='__main__':
    assert __debug__
    v=list(search())
    assert not v,v[0]
    print("No assignment passes.")
