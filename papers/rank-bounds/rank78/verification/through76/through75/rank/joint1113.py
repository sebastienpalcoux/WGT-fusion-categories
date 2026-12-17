"""Six fours, packets at five and seven, single phases at eleven and thirteen."""
from itertools import combinations, product
from collections import Counter, defaultdict
from math import prod, gcd
from functools import cache

from pairs import centered

N = 60
L = 16*9*11*13*gcd(*(x**N-1 for x in (2,3,11,13)))
MOD = 3*5*7*11*13
assert L == 6814407600 and L%MOD == 0
BASE = (3,11,13)
C = (1,5,7,35)
INTERVAL = range(2,62)
FREE = (1<<(60*60))-1

def bit(a,b):
    return 1<<((a-2)*60+b-2)

def exponents(mask):
    while mask:
        flag = mask & -mask
        a,b = divmod(flag.bit_length()-1,60)
        yield a+2,b+2
        mask -= flag

def powers(p,c):
    for a in INTERVAL:
        yield pow(p,2*a-1,L),a,True
        if 2*c>p:
            yield pow(p,a-1,L),a,False

def odd_masks():
    """Index signed residues by omitted prime, sign and possible a,b."""
    output = {p:defaultdict(int) for p in BASE}
    any_a = {b:sum(bit(a,b) for a in INTERVAL) for b in INTERVAL}
    any_b = {a:sum(bit(a,b) for b in INTERVAL) for a in INTERVAL}
    for c in C:
        for (x,a,U),(y,b,V) in product(powers(11,c),powers(13,c)):
            if not U and abs(centered(c*y,11))>3:
                continue
            if not V and abs(centered(c*x,13))>3:
                continue
            for s in (-1,1):
                output[3][s*c*x*y%L,s] |= bit(a,b)
        for p,q in ((11,13),(13,11)):
            for u,(y,b,V) in product(range(1,62),powers(q,c)):
                h = pow(3,u,L)
                if not V and abs(centered(c*h,q))>3:
                    continue
                if u==1:
                    if 6*c<=p*p:
                        continue
                    mask = bit(2,b) if p==11 else bit(b,2)
                else:
                    mask = any_a[b] if p==11 else any_b[b]
                for s in (-1,1):
                    output[p][s*c*h*y%L,s] |= mask
    return output

def eight(odd):
    A,B,D = ({(z,s):v for (z,s),v in odd[t].items()
              if (1+z)%t==0 and centered(-z,7) in (0,1)
              and abs(centered(z,5))<=1} for t in BASE)
    hits = set()
    for (x,s),(y,u) in product(A,B):
        z,t=(-1-x-y)%L,-1-s-u
        mask = A[x,s]&B[y,u]&D.get((z,t),0)
        for a,b in exponents(mask):
            hits.add((a,b,x,y,z,s,u,t))
    assert not hits
    assert (len(A),len(B),len(D))==(2040,462,660)
    print("Single 11,13 and ordinary 7   eight odds   lists",len(A),len(B),len(D),"   triples 0")


def packet(p):
    for A in product((0,1) if p==5 else range(-2,3),repeat=3):
        if sum(A)%2!=1:
            continue
        h = (1-sum(A))//2
        E = tuple(x+h for x in A)
        if sum(x*x for x in A+E)<=p-1:
            yield A+E

def values(p):
    classes = defaultdict(list)
    for a,b,c in product(range(p),repeat=3):
        shift = -(1+a+b+c)*((p+1)//2)%p
        R = a,b,c,(a+shift)%p,(b+shift)%p,(c+shift)%p
        classes[tuple(x==0 for x in R)].append(R)
    return classes

@cache
def meet(x,y):
    # One position in the pair is odd. Here x,y are squarefree supports.
    v = gcd(x,y)
    if v==1:
        return False
    if gcd(v,429)>1:
        return True
    bound = prod(t for t in (5,7) if x*y%t)
    if v<=bound or x*y%11 or x*y%13:
        return False
    return True

def signatures():
    tables = [values(t) for t in BASE]
    coeff = tuple((MOD//p)*pow(MOD//p,-1,p) for p in (5,7,*BASE))
    out = set()
    for h,k in product(packet(5),packet(7)):
        if ((1+sum(i*j for i,j in zip(h,k)))**2 >
            (4-sum(x*x for x in h))*(6-sum(x*x for x in k))):
            continue
        pairs = list(zip(h[:3],k[:3]))
        if pairs!=sorted(pairs):
            continue
        for B in product(*tables):
            if any(sum(mask[i] for mask in B)<2 for i in range(3)):
                continue
            U = tuple(prod(t for t,r in zip(BASE,B) if r[i])
                      *(5 if h[i]==0 else 1)*(7 if k[i]==0 else 1)
                      for i in range(6))
            if 1 in U or MOD in U[3:]:
                continue
            if any(not meet(U[i],U[j]) for i in range(3) for j in range(i+1,6)):
                continue
            for T in product(*(table[m] for table,m in zip(tables,B))):
                V = [tuple(-x for x in h),tuple(-x for x in k),*T]
                row = tuple(sum(c*x for c,x in zip(coeff,r))%MOD for r in zip(*V))
                assert all((1+sum(row[:3])+2*(row[i+3]-row[i]))%MOD==0 for i in range(3))
                order = sorted(range(3),key=lambda i:(row[i],row[i+3]))
                out.add(tuple(row[i] for i in order)+tuple(row[i+3] for i in order))
    return sorted(out)

def four(odd):
    rows = signatures()
    powers = [{pow(t,u,L) for u in range(1,60+h)}
              for t,h in ((2,4),(3,2),(11,1),(13,1))]
    @cache
    def odd_power_list(v):
        terms = {1}
        for p,opts in zip(BASE,powers[1:]):
            if v%p==0:
                terms = {x*y%L for x,y in product(terms,opts)}
        return terms

    @cache
    def code(v,even):
        c = gcd(v,35)
        opts = odd_power_list(gcd(v,429))
        vals = {x*c%L for x in opts}
        if even:
            vals = {x*y%L for x,y in product(vals,powers[0])}
        table = defaultdict(set)
        for val in vals:
            for z in (val,(-val)%L):
                table[z%MOD].add(z)
        return table

    indices = defaultdict(int)
    for table in odd.values():
        for (x,s),allowed in table.items():
            indices[x] |= allowed
    def allowed(x):
        return FREE if x%429==0 else indices[x]
    @cache
    def get(x,e):
        full = code(gcd(x,MOD),e)[x]
        return full if e else {z for z in full if allowed(z)}

    nonempty = triples = 0
    for R in rows:
        Q = tuple(get(v,i>=3) for i,v in enumerate(R))
        if not all(Q):
            continue
        nonempty += 1
        k = min(range(3),key=lambda k:len(Q[k+3])*sum(len(Q[i]) for i in range(3) if i!=k))
        i,j = (i for i in range(3) if i!=k)
        a,b,c = Q[i],Q[j],Q[k]
        d,e,f = Q[i+3],Q[j+3],Q[k+3]
        for h in f:
            A = [x for x in a if (-1-x-h)%L in e]
            if not A:
                continue
            B = [y for y in b if (-1-y-h)%L in d]
            for x,y in product(A,B):
                z = (1+x+y+2*h)%L
                if z not in c:
                    continue
                triples += 1
                assert not (allowed(x)&allowed(y)&allowed(z)), (R,x,y,z,h)
    assert (len(rows),nonempty,triples)==(235,109,41)
    print("Single 11,13 and ordinary 7   four odds   signatures, lists, shifts",
          len(rows),nonempty,triples,"   survivors 0")

def verify():
    assert all(pow(p,h+N,L)==pow(p,h,L) for p,h in ((2,4),(3,2),(11,1),(13,1)))
    odd = odd_masks()
    eight(odd)
    four(odd)

if __name__=='__main__':
    verify()

