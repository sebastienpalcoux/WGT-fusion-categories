"""A doubled packet at seven and an isolated seventeen."""
from itertools import product
from math import gcd
from pairs import centered,exponent_pairs

def verify():
    n=60
    L=16*27*gcd(2**n-1,3**n-1)
    assert L%385==0
    odd,threefree,both,free17=[],[],[],[]
    all_rows=set()
    for (i,j),f,h in product(exponent_pairs(n),(1,5,11,55),(0,1,3)):
        if h==0:
            if i<4 and 2*(1<<i)*f<=289:continue
            if j<3 and 2*3**j*f<=289:continue
        if i==j==0 and (h!=3 or f==1):continue
        d=(1<<i)*3**j*f*17**h
        if abs(centered(d,5))>1 or abs(centered(d,11))>2:continue
        k=centered(-2*d,7)
        if abs(k)>2:continue
        assert k!=0
        term=((d if k>0 else -d)%L,abs(k))
        all_rows.add(term)
        if i==j==0:both.append(term)
        elif i==0:odd.append(term)
        elif j==0:threefree.append(term)
        elif h==0:free17.append(term)
    lengths=tuple(map(len,(odd,threefree,both,free17,all_rows)))
    assert lengths==(173,515,1,5202,16828)
    omitted=set(free17)
    for A,B,C in ((odd,threefree,omitted),(both,free17,all_rows)):
        for (x,h),(y,k) in product(A,B):
            assert ((1-x-y)%L,5-h-k) not in C

    n=144
    L=16*27*17*gcd(2**n-1,3**n-1,17**n-1)
    for p,u in ((2,4),(3,3),(17,1)):
        assert pow(p,u+n,L)==pow(p,u,L)
    H={pow(2,i,L)*pow(3,j,L)%L
       for i in range(4,4+n) for j in range(3,3+n)}
    assert len(H)==5184
    for f in (35,55,77,385):
        targets={(f*pow(17,a,L)+s)%L
                 for a in range(1,n,2) for s in (1,-1)}
        for h in range(1,771):
            if gcd(h,6*17*f)==1:
                assert all(h*z%L not in targets for z in H)
    print("Doubled seven and isolated seventeen",lengths,
          "large parts",len(H),"solutions 0")

if __name__=="__main__":
    verify()

