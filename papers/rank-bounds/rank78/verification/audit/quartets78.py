"""Last two five-packet quartets in sq:fusion57q, checked independently."""
from math import gcd,prod
from itertools import product
assert __debug__
for M,H,n in ((582120,(44,594,-1176,539),544),(2358720,(224,624,-756,-91),720)):
    assert sum(H)==1 and all(x%5==4 for x in H)
    degrees=tuple(map(abs,H))
    assert all(M%d==0 for d in degrees)
    D=min(degrees)
    assert D**2<M and degrees.count(D)==1
    # The two constraints on chi_Z are tested as divisibilities.
    # With g = gcd(D,d_Z), the permitted step is 5D/g.
    choices=[tuple(u for u in range(1-D,D) if (D-u)*gcd(D,d)%(5*D)==0)
             for d in degrees]
    assert prod(map(len,choices))==n
    print('M',M,'signed terms',H,'degree',D,'allowed arrays',n)
    possible=[]
    for x in product(*choices):
        if sum(h*u for h,u in zip(H,x))!=D:continue
        value=sum(h*u*u for h,u in zip(H,x))
        possible.append(value)
        print('First moment holds at',x,'second moment',value)
    assert len(possible)==3 and D*D not in possible
    print('Required second moment',D*D,'impossible. Strong-power margin',D**4-25*M)
print('Neither quartet survives.')
