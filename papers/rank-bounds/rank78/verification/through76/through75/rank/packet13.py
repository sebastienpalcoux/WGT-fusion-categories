"""A moving orbit at thirteen and three fixed odd degrees 105."""
from collections import defaultdict
from itertools import combinations, product
from math import gcd
from more import period
from pairs import centered, exponent_pairs


def verify():
    L = period(36)
    assert L % (16*27*455) == 0
    lists = defaultdict(list)
    third = defaultdict(list)
    for (a,b),c in product(exponent_pairs(36,1),(5,7,35)):
        d = 2**a*3**b*c % L
        k = centered(-2*d,13)
        if abs(k) not in (1,2) or gcd(105,d) < 7:
            continue
        z = d if k > 0 else -d
        lists[c].append(z)
        third[z % L].append(z)
    counts = tuple(len(lists[c]) for c in (5,7,35))
    assert counts == (493,507,507)
    # One of the three terms omits seven and one omits five.
    # Requiring exactly one moving term would only narrow these lists.
    for a,b in product(lists[5], lists[7]):
        for c in third.get((316-a-b) % L, ()):
            if gcd(a,b,c,105) != 1:
                continue
            if all(gcd(x,y,L) >= 7 for x,y in combinations((a,b,c),2)):
                raise AssertionError((a,b,c))
    print("Thirteen of index two   lists",counts,"  signed sum 316   survivors 0")


if __name__ == '__main__':
    verify()

