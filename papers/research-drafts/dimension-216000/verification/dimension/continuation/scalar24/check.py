"""Two negative compressions at 24. Integer-only finite calculations."""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product


def twelve():
    import shapelist
    counts = Counter()
    subsets = Counter()
    for kind,n,r,A in shapelist.records(False):
        if all(abs(x)!=3 for x in r[:n]):
            continue
        B = [[x + 2*(i==j) for j,x in enumerate(row)] for i,row in enumerate(A[:n])]
        if any(sum(x*y for x,y in zip(row,r)) % 35 for row in B):
            continue
        counts[kind] += 1
        for p in (5,7):
            free = [j for j in range(n) if r[j] % p]
            for mask in range(1 << len(free)):
                R = [j for k,j in enumerate(free) if mask >> k & 1]
                if not any(abs(r[j])==3 for j in R):
                    continue
                x = [sum(row[j]*r[j] for j in R) for row in B]
                if any(t % p for t in x):
                    continue
                subsets[p] += 1
                assert not any(t % 35 for t in x)
    print('minimum twelve, shapes',sorted(counts.items()),'subsets',sorted(subsets.items()))


def corrections():
    ordinary = 0
    nonzero = []
    for r,eta,a,b in product(range(1,24,2),(1,-1),(-1,5),(-1,7)):
        M = abs(a*b)
        tau = -eta*(a*b//M)
        for n5 in range(1+6*r//49 if a<0 else 1):
            for n7 in range(1+8*r//25 if b<0 else 1):
                for t in range(1+48*r//35 if a==b==-1 else 1):
                    R = r-49*n5-25*n7+35*t
                    if (tau*M*R-1) % 8:
                        continue
                    if a==b==-1:
                        x,y,z = 392*n5,150*n7,35*t
                        if min(x-z,y-z,48*r-x-y+z)<0:
                            continue
                    if 165*abs(16*R*105*M-tau*r) > 7*105*M*(33*r*(24-r)-2*r*r):
                        continue
                    if n5 or n7 or t:
                        assert a==b==-1
                        nonzero.append((r,R,tau,n5,n7,t))
                    else:
                        ordinary += 1
    print('unadjusted',ordinary,'adjusted',sorted(nonzero))
    assert sorted(nonzero)==[(11,7,-1,1,1,2),(13,9,1,1,1,2),(19,1,1,2,1,3)]


def eleven():
    """Only positive terms are needed for the weight difference and omissions."""
    options = []
    for g,h,k in product((1,2,4),(15,21,35,105),range(-11,12)):
        if k % (2*g) != g: continue
        d = g*h
        c = 105*k*k+k*d
        assert 4*c >= 315*(k*k-g*g)
        if 0<c<=3244:
            options.append((c,k*k-g*g,k*k,d))
    options.sort(reverse=True)

    def visit(i,left,diff,w,w3,see5,see7):
        if w>143 or w-diff>95 or 4*left < 315*(30-diff):
            return 0
        if not left:
            return int(diff>=30 and w3>=14 and see5 and see7)
        if i==len(options):
            return 0
        c,u,v,d = options[i]
        total = visit(i+1,left,diff,w,w3,see5,see7)
        if c<=left:
            total += visit(i,left-c,diff+u,w+v,w3+(v if d%3 else 0),
                           see5 or d%5!=0,see7 or d%7!=0)
        return total

    count = visit(0,3244,0,0,0,False,False)
    print('r=11 positive types',len(options),'lists',count)
    assert count==0


def choices(m,t,r):
    bound = r*(t-m*(r-8))
    options = []
    for d in range(2,44101):
        if 14700%d or sum(d%p==0 for p in (3,5,7))<2:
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
    surviving = []
    for L in choices(m,t,r):
        N[0] += 1
        for j,p in enumerate((3,5,7),1):
            w = weight(L,m,p,r)
            if not w or (p==3 and 11*w<r*r):
                break
            N[j] += 1
        else:
            assert m==3675 and t==1 and r==3
            surviving.append(L)
    print(m,t,r,*N)
    return surviving


def mincost(p,l):
    """Check for S_p of cost at most five, retaining six as lower bound."""
    q = 35//p
    types = [(d,e) for d in (4*q,8*q,4*q*q,8*q*q) for e in (-2,-1,1,2)
             if (e-l*d)%3==0]
    best = 6
    for n in range(1,6):
        for S in combinations_with_replacement(types,n):
            c = sum(e*e for d,e in S)
            if c<best and (l+3+sum(d*e for d,e in S))%(p*p)==0:
                best = c
    return best


def last(records):
    eligible = set()
    for L in records:
        sub = [(d,k) for d,k in L if d%3]
        for mask in range(1,1<<len(sub)):
            I = tuple(sorted(x for i,x in enumerate(sub) if mask >> i & 1))
            if (3+sum(d*k for d,k in I))%3==0:
                eligible.add(I)
    print('I3 choices',sorted(eligible))
    cases = set()
    for I in eligible:
        for l in range(-2,9):
            if l%3==0:
                continue
            values = [[e for e in range(-5,6) if (e-l*d)%3==0] for d,k in I]
            for E in product(*values):
                if 3*(l+3)+sum(k*e for (d,k),e in zip(I,E)):
                    continue
                left = 36-(l-3)**2-sum(e*e for e in E)
                if left<2:
                    continue
                c5,c7 = mincost(5,l),mincost(7,l)
                cases.add((l,left,c5,c7))
                assert c5+c7>left
    print('l3, residual, minimum costs',sorted(cases))


if __name__=='__main__':
    twelve()
    corrections()
    eleven()
    print('m tau r all test3 test5 test7')
    records = []
    for m,t in product((105,525,735,3675),(1,-1)):
        records += lists(m,t)
    last(records)
