"""Two pairs at seven with mixed five and an index-one packet at thirteen."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from mixed5 import quartets, seven
from more import period
from pairs import centered
from mixtransfer75 import reserve, c, w


def verify():
    n = 36
    L = period(n)
    info, quart = quartets(13,1,n)
    places, rows = seven(13,1,n,quart)
    assert (*info,len(rows)) == (38,1874,14,14,6)
    def signed(d):
        k = centered(-d,7)
        assert abs(k) == 1
        return k*d % L
    code = places[1]
    odd = {signed(x) for x in code if x%2}
    even = defaultdict(set)
    for x,(a,b,g) in code.items():
        if a:
            even[a if a < 4 else 4+(a-4)%n].add(signed(x))
    assert len(odd) == 25 and sum(map(len,even.values())) == 1502
    targets = set()
    for row in rows:
        u, = [2**a*3**b*g % L for a,b,g in row if g%7]
        assert u%2 == 0
        targets.update((1-signed(u)-x)%L for x in odd)
    assert not any(2*(y+z)%L in targets for group in even.values()
                   for y,z in combinations_with_replacement(group,2))

    for j in (1,2):
        for x in range(6):
            R,C,D = reserve(13,j,x)
            R += w
            if j == 2 and x == 0:
                C += c(42)
            assert R-C-F('0.1668') < F('0.0677')
            assert R-C-D-F('0.1668') < F('0.04869')
            if j == 1 and x<=1:
                H = 17*c(10)+3*c(40)+6*c(42)+c(130)-c(42)+2*x*c(6)+D
                assert R-H < F('0.02650')
    print('Mixed five, thirteen, two pairs at seven   rows',len(rows),
          'odd/even lists', len(odd), sum(map(len,even.values())), 'matches 0')


if __name__ == '__main__':
    verify()
