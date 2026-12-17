"""Moving neutral pairs in mixed dyadic blocks."""
from itertools import product
from collections import Counter

def psd(A,D,U):
    G=[[16*D[i]*(i==j)-sum(A[k][i]*D[k]*A[k][j]for k in range(2))
         -4*sum(r*u[i]*u[j]for u,r in U)for j in range(2)]for i in range(2)]
    return min(G[0][0],G[1][1],G[0][0]*G[1][1]-G[0][1]**2)>=0
def moving(fixed):
    D=(2,1) if fixed else (2,2)
    opts=[]
    for u in (((0,1),(2,1),(-2,1),(1,0))if fixed else ((1,1),(1,-1),(1,0))):
        c,d=u
        for r in (1,2,4,8):
            if r*(c*c+2//D[1]*d*d)<=8 and (d or r>1):
                opts.append((u,r))
    opts+=[((2,0),2)]+([((0,2),1)]if fixed else [((2,2),1),((2,-2),1)])
    def append(A,U=(),k=0):
        if psd(A,D,U):
            yield U
            for i in range(k,len(opts)):
                yield from append(A,U+(opts[i],),i)
    for p in (1,3,5,7):
        for j,l in product(range(-7,8,2),repeat=2):
            if fixed:
                if (p-j)%4 or (j-l)%4:continue
                A=(((p-2*j+l)//4,(p-l)//4), ((p-l)//2,(p+2*j+l)//2))
            else:
                A=((p,j),(j,l))
            for U in append(A):yield D,A,U
def write(name,iterator):
    counter=Counter()
    with open(name+'.in','w')as fp:
        for D,A,U in iterator:
            counter[len(U)]+=1
            print(len(A),len(U),*(v for w,row in zip(D,A) for v in (w,)+row),
                *(x for u,r in U for x in (r,)+u),file=fp)
    print(name,sum(counter.values()),counter,flush=True)
write('fixedpair',moving(True))
write('doublepair',moving(False))
