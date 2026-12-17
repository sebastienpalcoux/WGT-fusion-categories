"""Cross-check sq:fusion713 by direct enumeration of symmetric normalized entries."""
assert __debug__
from itertools import combinations, combinations_with_replacement, product
from math import gcd,lcm,prod
T=[(-351,-105,455),(-105,-91,195),(-2275,-351,2625),(-2835,-91,2925)]
for t in T:
    I=range(3)
    D=list(map(abs,t))
    P=list(combinations(I,2))
    mmin=lcm(*D,8*9*5*7*13)
    H=[gcd(D[i],D[j]) for i,j in P]
    candidates=[]
    counts=[0,0,0]
    for z in product(*(range(2-h,h,2) for h in H)):
        q=[[0]*3 for i in I]
        for (i,j),w,g in zip(P,z,H):
            q[i][j]=w*(D[i]//g)
            q[j][i]=w*(D[j]//g)
        for i in I:
            rhs=-D[i]-sum(t[j]*q[i][j] for j in I)
            if rhs%t[i] or abs(rhs//t[i])>=D[i] or rhs//t[i]%2==0:break
            q[i][i]=rhs//t[i]
        else:
            counts[0]+=1
            B=[]
            for size in [2,3]:
                B.extend(prod(D[i] for i in W)+sum(t[j]*prod(q[i][j] for i in W) for j in I) for W in combinations_with_replacement(I,size))
                if any(x<0 or x%(2*mmin) for x in B):break
                counts[size-1]+=1
            else:
                C=gcd(*B)//2
                assert C>0
                a=mmin
                while a<=C:
                    b=a
                    while b<=C:
                        m=b
                        while m<=C:
                            if C%m==0:
                                for e,j in product([-1,1],range(1,5)):
                                    if (m//7-e)%7 or (j*m//13-e)%13:continue
                                    vi=[D[i]+q[i][i]+3*sum(q[i][k] for k in I if k!=i)+8*t[i]//D[i] for i in I]
                                    candidates.append((m,e,j,vi,q))
                            m*=5
                        b*=3
                    a*=2
    print(t,counts,candidates)
