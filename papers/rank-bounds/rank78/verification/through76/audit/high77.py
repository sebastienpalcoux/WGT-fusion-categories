"""A direct upper bound on three large-denominator extensions for job 498."""
from fractions import Fraction as F
assert __debug__

# S={2,3,5,7,11}, m=6, j_7=2, sparse 5 and 11, only mixed edge 6.
# Covers all exponents with M_3 >= 3^112. See the proof after
# sq:matched-six76 and the bound in sq:signedgap77.
head={4:6,7:14,25:5,125:4,300:1,3456:1,32768:1,2733750:2,11**8:11}
variants=[{6:10,8:2,18:6,24:2},
          {6:6,8:10,18:2,24:1,72:1},
          {6:6,8:8,9:1,12:3,18:2}]
K=300000000
B=10**9
H=3**112
assert K<B and 2*B*(B+1)<H
# At least six distinct non-vacuum hits have denominator above B.
# All as-yet unlisted non-vacuum denominators are above K.
for index,extra in enumerate(variants,1):
    assert not head.keys() & extra.keys()
    counts=head | extra
    assert max(counts)<K and sum(counts.values())==65
    unknown=76-1-sum(counts.values())
    required=1-sum(F(n,d*d) for d,n in counts.items())
    upper=F(1,H*H)+F(6,(B+1)**2)+F(unknown-6,(K+1)**2)
    assert unknown==10 and upper < F(51,10**18) < F(55,10**18) < required
    print('Variant',index,'required fraction',required,'remaining slots',unknown)
    print('  Denominator counts',' '.join(f'{d}:{counts[d]}' for d in sorted(counts)))
print('For each list, the vacuum and ten missing terms contribute < 51/10^18.')
print('Required contribution > 55/10^18. No extension is possible.')
