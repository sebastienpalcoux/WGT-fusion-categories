from collections import defaultdict
from itertools import product
from sparse76 import runs

def both(p,q,A,B,high=(112,112),low=(3,2)):
    assert (p,q,A,B)==(5,7,2,2)
    top=((A+B)*2**(high[0]-1)*3**(high[1]-1)+1)**4
    def listed(x,y,c):
        z=x**3
        i=2
        candidates=defaultdict(list)
        while z<=top:
            for h in range(1,c+1):
                candidates[pow(z*h,-1,y*y)].append((z,i))
            z*=x*x
            i+=1
        return candidates
    Ps,Qs=listed(p,q,B),listed(q,p,A)
    for a,b,sign in product(range(low[0],high[0]),range(low[1],high[1]),(1,-1)):
        U=sign*2**a*3**b
        bound=((A+B)*abs(U)+1)**4
        for x,y,L,X,Y in ((p,q,Ps,A,B),(q,p,Qs,B,A)):
            for P,i in L.get(U%(y*y),()):
                if P>bound:break
                for j,d in runs(U*P,y,Y,2):
                    Q=y**(2*j-1)
                    if P>=Q:continue
                    for k,e in runs(U*Q,x,X,2):
                        if k==i:yield a,b,sign,x,i,e,j,d

if __name__=='__main__':print(list(both(5,7,2,2)))
