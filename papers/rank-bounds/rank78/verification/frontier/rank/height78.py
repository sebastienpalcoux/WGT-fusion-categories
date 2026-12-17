"""CRT using the absolute height at actual rank 77 and the packet degree."""
from itertools import combinations_with_replacement
from sparse76 import few


def residues():
    # Least significant digit positive. Allow at most two more units.
    return sorted({1+sum(25**j for j in J) for t in range(3)
                   for J in combinations_with_replacement(range(25),t)})


def root(q,R,h):
    # q^b == R (mod 5^h).
    b=0
    for i in range(1,h+1):
        m=5**i
        d=1 if i==1 else 4*5**(i-2)
        found=[a for a in range(b,b+m//5*4,d) if pow(q,a,m)==R%m]
        assert len(found)==1
        b=found[0]
    return b


def lift(h=50):
    P=5**h
    L=4*5**(h-1)
    assert L>2**79 and len(residues())==351
    for p,q,A in [(2,3,16),(3,2,8)]:
        s=root(q,p,h)
        r=[root(q,pow(7*C,-1,P),h) for C in residues()]
        u=min((b+e-a*s)%L for a in range(2,A+1) for b in r for e in [0,L//2])
        print("Small",p,"upper",A,"other exponent at least",u)
        assert pow(q,L//2,P)==P-1 and u>=2**79


def verify():
    lift()
    assert (2**16*5**49)**5<3**430 and (3**8*5**49)**5<2**650
    L=set()
    for low,high in (((2,2),(17,430)),((17,2),(650,9))):
        for a,b,s,h,t,k in few(5,3,1,0,{7:1},low=low,high=high):
            g=2*h-1
            if g>49:continue
            if min((2**a*5**g)**5//3**b,(3**b*5**g)**5//2**a)<7:continue
            L.add((a,b,g,t))
    print("Records",len(L))
    for t in sorted(L):print(*t)
    expected={(a,7*a-6,3,(3,)) for a in range(2,7)}
    expected.update((a,7*a-48,3,(2,)) for a in range(8,17))
    expected.update({(16,6,5,(3,0)),(37,4,3,(1,)),(44,2,3,(3,))})
    assert L==expected


if __name__=="__main__":
    if not __debug__:raise SystemExit("Enable assertions.")
    verify()
