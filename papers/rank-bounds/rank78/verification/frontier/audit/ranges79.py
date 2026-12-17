"""Check the four-fours congruences by listing full exponent classes."""
from functools import cache,lru_cache
from itertools import product
from math import lcm, prod
from pathlib import Path
import sys

assert __debug__ and len(sys.argv)==2
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from power477 import rows
from power478 import rows as newrows

@cache
def cycle(u,q):
    pos={}
    z=1
    while z not in pos:
        pos[z]=len(pos)
        z=z*u%q
    assert z==1
    return pos

def data(p,N,c,h):
    for a in range(2,2+h//2):
        if c:yield p,a,c
        else:
            for d in range(1,N+1):
                for e in range(0,N+1-d):
                    yield p,a,d+p*p*e

def merged(entries):
    # Merge the factors multiplying s*2^alpha*3^beta one at a time.
    D=1
    L=1
    for p,z in entries:
        D+=L*((z-D)*pow(L,-1,p)%p)
        L*=p
    assert all((D-z)%p==0 for p,z in entries)
    return D,L

def congruences(J,P,power=3):
    h=lcm(12,*(q-1 for q in J),*(p-1 for p,N,c in P))
    for parts in product(*(data(*arg,h) for arg in P)):
        U=prod(J)*prod(p**(2*a-1) for p,a,c in parts)
        entries=[(q,j*(U//q)) for q,j in J.items()]
        entries.extend((p if len(P)==2 else p**power,c*(U//p**(2*a-1)))
                       for p,a,c in parts)
        yield merged(entries),parts

@lru_cache(maxsize=16)
def complete(D,L):
    A=cycle(pow(2,-1,L),L)
    B=cycle(3,L)
    inv=pow(D,-1,L)
    pairs=[]
    for z,i in A.items():
        t=inv*z%L
        if t in B:pairs.append((i,B[t],1))
        if L-t in B:pairs.append((i,B[L-t],-1))
    return len(A),len(B),pairs

def check():
    for row,(J,P,(m,r,n,s)) in enumerate(rows,1):
        found=count=total=0
        for (D,L),parts in congruences(J,P):
            total+=1
            a,b,pairs=complete(D,L)
            if not pairs:continue
            found+=1
            count+=len(pairs)
            assert a%m==b%n==0
            possible={(x%12,y%12) for x,y,sign in pairs}
            assert all(x%m==r and y%n==s for x,y,sign in pairs)
            if P==((5,1,1),):
                d=parts[0][1]
                assert a%12==b%12==0
                assert possible=={((2*d-2)%12,(6-2*d)%12)}
            if P==((7,1,1),(13,1,1)):
                d=parts[0][1]
                assert a%12==0 and {x for x,y in possible}=={(2-2*d)%12}
        assert count
        print('Row',row,'modulus', L,'periods',a,b,'compatible',found,'of',total,
              'signed pairs',count,'progressions',(m,r,n,s))
    for row,(p,c,J,expected) in enumerate(newrows,len(rows)+1):
        found=count=total=0
        for u in range(1,c+1):
            for (D,L),parts in congruences(J,((p,u,u),),2):
                total+=1
                a,b,pairs=complete(D,L)
                if not pairs:continue
                found+=1
                count+=len(pairs)
                assert expected
                m,r,n,s=expected
                assert a%m==b%n==0
                assert all(x%m==r and y%n==s for x,y,sign in pairs)
        assert bool(expected)==bool(count)
        print('Row',row,'modulus', L,'periods',a,b,'compatible',found,'of',total,
              'signed pairs',count,'progressions',expected)
    print('All four-fours exponent progressions verified.')

if __name__=='__main__':check()
