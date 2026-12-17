"""Three near misses at rank 76. Check weights, signed packet and proper gcd."""
from math import gcd
assert __debug__
M=46800
common={4:4,10:8,13:13,325:1,400:1,450:2,624:1,720:1,1170:2}
extras=({6:12,8:14,9:1,18:8,20:1,40:1,50:1,100:4},
        {6:12,8:14,9:1,18:8,20:1,50:3,100:2,200:1},
        {6:10,8:19,18:4,20:2,50:1,90:2,100:4})
for n,extra in enumerate(extras,1):
    assert set(common).isdisjoint(extra)
    slots=sorted(b for b,r in {**common,**extra}.items() for _ in range(r))
    assert len(slots)==75 and all(M%b==0 and b<M for b in slots)
    assert 1+sum((M//b)**2 for b in slots)==M*M
    p=13
    H=[M//b for b in slots if not b%p and b>p]
    K=[(-d+p//2)%p-p//2 for d in H]
    assert H==[144,75,40,40] and K==[-1,3,-1,-1]
    assert sum(k*d for k,d in zip(K,H))==1 and sum(k*k for k in K)==12
    assert gcd(H[0],H[1])==3 and 2*gcd(H[0],H[1])<=p
    print(n,'denominators with multiplicities',*sorted({**common,**extra}.items()))
    print('Rank',len(slots)+1,'dimension',M*M,'packet',H,K,'gcd',gcd(H[0],H[1]),'excluded')
