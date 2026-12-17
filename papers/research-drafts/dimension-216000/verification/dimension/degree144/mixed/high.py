"""The neutral fifth high at d_X=144."""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd


def signed(x):
    assert x % 5 in (1, 4)
    return x if x % 5 == 1 else -x


def part(x, p):
    return next(a for a in (1, p, p*p, p**3, p**4) if x % (p*a))


def lists():
    low = (21,24,36,56,84,126,144,196,294,336,441,504,784,1176,1764,7056)
    high = [5*t for t in range(2, 7057) if not 7056 % t and
            (t % 4 == 0 or t % 21 == 0)]

    def marks(x):
        yield '-'
        if x % 21 == 0 and x % 8:
            yield 'P'
        if x in (24, 36, 144):
            yield 'Q'
        if x in (56, 196, 784):
            yield 'T'

    for n in range(1, 4):
        for extra in combinations_with_replacement(low, n):
            d = (1, 144) + extra
            for tags in product(*(marks(x) for x in extra)):
                if 'T' not in tags:
                    continue
                labels = ('U', 'Q') + tags
                for D in high:
                    if any(gcd(D, x) == 1 for x in d[1:]):
                        continue
                    if n == 3 and all((sum(map(signed, d))-4*k*D) % (5*D)
                                      for k in (1, -1)):
                        continue
                    if any((1+sum(signed(x) for x, t in zip(d,labels) if t == b)) % part(D,p)
                           for b, p in (('P',2), ('Q',7), ('T',3))):
                        continue
                    for inside in (0,1) if D % 8 else (0,):
                        if labels.count('P') + inside == 0:
                            continue
                        outside = sum(x % 16 != 0 and t not in 'UP' for x,t in zip(d, labels))
                        outside += not inside and D % 16 != 0
                        if outside != 1:
                            yield D, inside, d, labels


def last(D, t):
    for l in range(-4,25):
        if l % 5 == 0:
            continue
        y = -5-l
        for x,z in product(range(-15,16), repeat=2):
            if (l+x) % 5 or (l+z) % 5:
                continue
            for k in (1,-1):
                if (k-l*(D//5)) % 5:
                    continue
                i = signed(t)//t * (15-2*l+x+z) if t else 0
                if (l-10)**2+x*x+z*z+y*y+i*i+25 > 225:
                    continue
                if (y+3*x+3*z) % 49 or (y-t*i-5*k*D) % 16:
                    continue
                yield l, x, z, y, i, k


def main():
    rows = list(lists())
    count = Counter(D for D,_,_,_ in rows)
    print('fifth high orbits', sorted(count.items()))
    assert count == {60:4, 105:10, 120:1, 210:2, 315:3, 630:1}
    for D, inside, d, labels in rows:
        if D % 9:
            assert D % 3 == 0
            outside = sorted(x for x,m in zip(d,labels) if m not in 'UT' and x % 9)
            assert all(x % 3 == 0 for x in outside)
            assert len(outside) <= 1 or (D == 60 and outside == [21,294])
        else:
            assert inside
            assert labels.count('Q') == 2 and labels.count('T') == 1
            entries = sorted(zip(d,labels))
            for x in ((1,'U'), (144,'Q'), (144,'Q'), (784,'T')):
                entries.remove(x)
            assert len(entries) <= 1
            assert not entries or entries[0] in ((7056,'-'),(1764,'P'),(441,'P'))
            t = entries[0][0] if entries else 0
            print('last',D,t)
            assert not list(last(D,t))


if __name__ == '__main__':
    main()
