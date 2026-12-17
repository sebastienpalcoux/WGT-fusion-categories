"""Vacuum scalars and degree lists for the first homogeneous shape at degree 72."""
from functools import lru_cache
from itertools import product


def corrections():
    count = 0
    for r, eta, a, b in product(range(1,24,2), (1,-1), (-1,5), (-1,7)):
        if (a,b)==(5,7):
            continue
        M = abs(a*b)
        tau = eta*(a*b//M)
        for n5 in range(1+6*r//49 if a<0 else 1):
            for n7 in range(1+8*r//25 if b<0 else 1):
                for t in range(1+48*r//35 if a==b==-1 else 1):
                    R = r-49*n5-25*n7+35*t
                    if (tau*M*R-3)%8:
                        continue
                    if a == b == -1:
                        w5,w7,v = 392*n5,150*n7,35*t
                        if min(w5-v,w7-v,48*r-w5-w7+v)<0:
                            continue
                    if 495*abs(16*R*315*M-tau*r) > 7*315*M*(99*r*(24-r)-8*r*r):
                        continue
                    count += 1
                    assert n5==n7==t==0
    print("scalar choices",count)


def choices(m,t,r):
    bound = r*(t-m*(r-8))
    options = []
    for d in range(2,44101):
        if 44100%d or sum(d%p==0 for p in (3,5,7))<2:
            continue
        g = d&-d
        for k in range(-11,12):
            if k%(2*g)!=g or (d-t*m*k)%(8*(d//g)):
                continue
            c = m*k*k-t*k*d
            if 0<c<=bound:
                options.append((c,d,k))
    options.sort(reverse=True)

    @lru_cache(None)
    def feasible(i,b):
        if not b:
            return True
        if b<0 or i==len(options):
            return False
        return feasible(i+1,b) or feasible(i,b-options[i][0])

    def choose(i,b):
        if not b:
            yield ()
            return
        c,d,k = options[i]
        if feasible(i+1,b):
            yield from choose(i+1,b)
        if feasible(i,b-c):
            for L in choose(i,b-c):
                yield ((d,k),)+L
    yield from choose(0,bound)


def weight(L,m,p,r):
    modulus = p*p if m%(p*p)==0 else p
    best = {0:0}
    for d,k in L:
        if d%p:
            for x,w in list(best.items()):
                y = (x+d*k)%modulus
                best[y] = max(best.get(y,0),w+k*k)
    return best.get(-r%modulus,0)


def lists(m,t):
    r = t*pow(m,-1,8)%8
    N = [0]*4
    top = 0
    for L in choices(m,t,r):
        N[0] += 1
        for j,p in enumerate((3,5,7),1):
            w = weight(L,m,p,r)
            if not w or (p==3 and 11*w<r*r):
                break
            N[j] += 1
        else:
            top = max(top,weight(L,m,5,r))
    print(m,t,r,*N,top)
    if N[-1]:
        assert m==315 and 24*(r*r+top)<800 and (24*r)%7


if __name__=="__main__":
    corrections()
    for m,t in product((315,1575,2205),(1,-1)):
        lists(m,t)

