"""Small integer tests for complementary inertia on the principal three-block.
No nonstandard packages. All matrix power and remainder tests are exact.
"""
from collections import Counter
from functools import lru_cache


def bound(sequence, radius, sign):
    """Check the diagonal bound for powers 2, 4, ..., 128."""
    a = list(sequence)
    for _ in range(7):
        a = [sum(x*y for x,y in zip(a, a[k:]+[sign*z for z in a[:k]]))
             for k in range(len(a))]
        radius = radius**2
        if a[0] > radius:
            return False
    return True


def real_rows(m, w, budget=34, extra=1):
    """Symmetric circulant rows with all entries 1 mod 3."""
    def rec(j, room, prefix):
        if j > m//2:
            v = tuple(prefix+[prefix[i] for i in range(m-len(prefix),0,-1)])
            assert len(v) == m
            if sum(v)**2 + extra*w*m <= 36 and bound(v,6,1):
                yield v
            return
        copies = 1 if 2*j in (0,m) else 2
        for x in (-5,-2,1,4):
            if copies*x*x <= room:
                yield from rec(j+1,room-copies*x*x,prefix+[x])
    yield from rec(0,budget,[])


@lru_cache(None)
def imaginary_rows(m):
    """Symmetric matrices with successive rows shifted with a minus sign."""
    def rec(j,budget,prefix):
        if j > m//2:
            v = tuple(prefix+[-prefix[i] for i in range(m-len(prefix),0,-1)])
            assert len(v) == m
            if bound(v,3,-1):
                yield v
            return
        for x in range(-3,4):
            if 2*j == m and x:
                continue
            copies = 1 if j == 0 else 2
            if copies*x*x <= budget:
                yield from rec(j+1,budget-copies*x*x,prefix+[x])
    return tuple(rec(0,9,[]))


def constant_at_primitive(v, cyclotomic):
    a = list(v)
    while len(a) >= len(cyclotomic):
        c = a[-1]
        for j,x in enumerate(cyclotomic):
            a[j-len(cyclotomic)] -= x*c
        assert a.pop() == 0
    return not any(a[1:])

def test(neutral):
    counts = Counter()
    limit = 34 if neutral else 33
    for t in range(11 if neutral else 13,limit+1):
        if t == 12:
            continue
        for w,m in [(1,t),(2,t)] + ([(2,t//2)] if t%2==0 else []):
            if w*m > limit:
                continue
            for v in real_rows(m,w,36-2*neutral,int(neutral)):
                if t == m:
                    counts[t,w,m] += 1
                    assert (t,w) == (11,1)
                    assert not constant_at_primitive(v,[1]*11)
                    continue
                for z in imaginary_rows(m):
                    if any((x-y-3*(i==0))%2 for i,(x,y) in enumerate(zip(v,z))):
                        continue
                    counts[t,w,m] += 1
                    assert t == 18
                    assert not constant_at_primitive(z,[1,0,0,-1,0,0,1])
    print('Neutral' if neutral else 'Nontrivial cubic twist')
    print('Surviving rows before primitive-character tests')
    for key,count in sorted(counts.items()):
        print('t,w,m =',key,'count =',count)
    print('After primitive-character tests: 0')


if __name__ == '__main__':
    test(True)
    test(False)
