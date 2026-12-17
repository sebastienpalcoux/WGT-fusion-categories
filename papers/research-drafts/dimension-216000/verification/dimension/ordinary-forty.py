"""Ordinary 108000 squared. Compression on neutral five-free degrees at two."""
from itertools import combinations_with_replacement, product

# k at the singleton determines the entry at its companion pair.
pair = {1:-3, -1:3, 3:1, -3:-1}

def extras(q0):
    """Allowed (kappa,e,in U) for a 72."""
    for k,e in product((1,-1),(0,1)):
        yield k,e,0
        if (2*k+3*e-q0)%5 == 0:
            yield k,e,1

def lists():
    # A block orbit has k, multiplicity n and bit h marking an orbit of U.
    alphabet = list(product(sorted(pair),(1,2,3),(0,1)))
    for l in range(1,4):
        for J in combinations_with_replacement(alphabet,l):
            m = sum(n for k,n,h in J)
            mh = sum(n for k,n,h in J if h)
            cost = sum(16*n*(k*k+2*pair[k]**2) for k,n,h in J)
            if mh == 0 or cost >= 576:
                continue
            for b,L in product((1,2), range(1,5)):
                q0 = (1+b)*L%5
                H = sum(n*(k if b == 1 else pair[k]) for k,n,h in J if h)
                for g in range((575-cost)//64+1):
                    for G in combinations_with_replacement(extras(q0),g):
                        # a0 is the reduced diagonal at zero of V.
                        a0 = (q0-2*b*H-3*sum(k for k,e,u in G if u))%5
                        r0 = (a0+3*sum(k for k,e,u in G))%5
                        if not any((3*x-a0)%5 == 0 and
                                   (x-8)**2+cost+64*g <= 576
                                   for x in range(-15,32,2)):
                            continue
                        if any(u for k,e,u in G) and r0 != q0:
                            continue
                        if (mh*r0-2*H-3*L*pow(b,-1,5)*m)%5:
                            continue
                        yield J,b,L,G,a0,r0,(not G and cost < 256)

def matrices(J,b,L,r0,constant):
    """Symmetry with orbit weights, and known sums over marked targets."""
    l = len(J)
    marked = [i for i,(k,n,h) in enumerate(J) if h]
    target = []
    for k,n,h in J:
        c = 3*L*pow(b,-1,5) if constant else (2*k-L)*(3-2*b)
        target.append(c*n%5)
    # M is symmetric after weighting each row with n.
    p = marked[-1]
    free = [(i,j) for i in range(l) for j in range(i,l) if i != p and j != p]
    M = [[0]*l for i in J]
    for values in product(range(5),repeat=len(free)):
        for (i,j),v in zip(free,values):
            M[i][j] = M[j][i] = v
        for i in range(l):
            if i != p:
                M[i][p] = M[p][i] = (target[i]-sum(
                    M[i][j] for j in marked if j != p))%5
        M[p][p] = (target[p]-sum(M[p][j] for j in marked if j != p))%5
        if constant and any((sum(M[i])-n*(r0-2*(k if b == 1 else pair[k])))%5
                            for i,(k,n,h) in enumerate(J) if h):
            continue
        yield [[x*pow(n,-1,5)%5 for x in row] for row,(k,n,h) in zip(M,J)]


def half(J,b,L,G,a0):
    """Vacuum and 72 entries, membership in U and the ratio q."""
    size = 1+2*len(J)+len(G)
    A = [[0]*size for _ in range(size)]
    A[0][0] = a0
    U,q = [1],[(1+b)*L%5]
    for i,(k,n,h) in enumerate(J):
        j = 1+2*i
        U.extend((h*(b==1),h*(b==2)))
        q.extend((2*L%5,3*L%5))
        A[j][0], A[j+1][0] = 2*k%5, 2*pair[k]%5
        A[0][j], A[0][j+1] = 2*k*n%5, 4*pair[k]*n%5
    for j,(k,e,u) in enumerate(G,1+2*len(J)):
        U.append(u)
        q.append(q[0] if u else 2*k%5)
        A[0][j],A[j][0],A[j][j] = 3*k%5, 2*k%5, 3*e
    return A,U,q

def complete(A,R,S):
    for i,(row,y) in enumerate(zip(R,S)):
        a = 1+2*i
        for j,(r,s) in enumerate(zip(row,y)):
            b = 1+2*j
            A[a][b] = 2*(r+2*s)%5
            A[a][b+1] = 4*(r-s)%5
            A[a+1][b] = 2*(r-s)%5
            A[a+1][b+1] = 2*(2*r+s)%5

def spectra(A,U,q,second):
    def mv(x):
        return [sum(a*b for a,b in zip(row,x))%5 for row in A]
    assert mv(U) == q
    first = True
    colors = list(zip(U,q))
    marked = [i for i,u in enumerate(U) if u]
    while True:
        images = []
        for color in set(colors):
            x = [int(t==color) for t in colors]
            y = mv(x)
            if any(y[i] != y[0] for i in marked):
                return ()
            z = mv(y)
            w = mv(z)
            if first and any((2*a-b-c)%5 for a,b,c in zip(w,z,y)):
                first = False
            if second and any((4*a-c)%5 for a,c in zip(w,y)):
                second = False
            if not first and not second:
                return ()
            images.append(y)
        new = list(zip(colors,*images))
        if len(set(colors)) == len(set(new)):
            return tuple(i for i,ok in enumerate((first,second),1) if ok)
        colors = new

def run():
    inputs,tests,passed = 0,0,0
    out = set()
    for J,b,L,G,a0,r0,second in lists():
        inputs += 1
        A,U,q = half(J,b,L,G,a0)
        for R in matrices(J,b,L,r0,True):
            for S in matrices(J,b,L,r0,False):
                tests += 1
                complete(A,R,S)
                for mode in spectra(A,U,q,second):
                    passed += 1
                    seq = []
                    for (k,n,h),r,s in zip(J,R,S):
                        seq.extend([(k,h,sum(r)%5,sum(s)%5)]*n)
                    out.add((mode,tuple(sorted(seq)),b,L,G,a0))
    print('Lists',inputs,'matrices',tests,'passes',passed)
    for line in sorted(out):
        print(*line)

if __name__ == '__main__':
    run()

