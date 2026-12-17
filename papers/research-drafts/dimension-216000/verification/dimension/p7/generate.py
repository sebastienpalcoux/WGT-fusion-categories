from base import *

def positive(A,D,U):
    m=len(D)
    G=[[16*D[i]*(i==j)-sum(A[k][i]*D[k]*A[k][j] for k in range(m))
                 -4*sum(r*u[i]*u[j] for u,r in U)
        for j in range(m)]for i in range(m)]
    return psd(G) if m==3 else min(G[0][0],G[1][1],G[0][0]*G[1][1]-G[0][1]**2)>=0

def moving():
    opts=[]
    D=(2,1)
    for u in ((0,1),(2,1),(-2,1),(1,0)):
        c,d=u
        for r in (1,2,4,8):
            if r*(c*c+2*d*d)<=8 and (d or r>1):
                opts.append((u,r))
    def append(A,U=(),k=0):
        if positive(A,D,U):
            yield U
            for i in range(k,len(opts)):
                yield from append(A,U+(opts[i],),i)
    for p in (1,3,5,7):
        for j,l in product(range(-7,8,2),repeat=2):
            if (p-j)%4 or (j-l)%4:continue
            A=(((p-2*j+l)//4,(p-l)//4), ((p-l)//2,(p+2*j+l)//2))
            for U in append(A):yield A,U
def write(name,iterator):
    counter=Counter()
    with open(name+'.in','w')as fp:
        for A,U in iterator:
            counter[len(U)]+=1
            D=(2,1) if len(A)==2 else (1,1,1)
            print(len(A),len(U),*(x for r,a in zip(D,A) for x in (r,)+a),*(x for u,r in U for x in (r,)+u),file=fp)
    print(name,sum(counter.values()),counter,flush=True)
write('moving',moving())
write('fixed',((A,U)for A,U,G in trials()))

