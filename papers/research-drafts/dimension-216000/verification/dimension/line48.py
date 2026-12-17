"""The negative ternary line at degree 48. Uses the degree144 test modules."""
from pathlib import Path
import sys
from itertools import product
from collections import defaultdict
from functools import lru_cache

sys.path.insert(0, str(Path(__file__).resolve().parent / 'degree144'))
from active import active_degrees, joint_records


def records():
    rows = {p: list(active_degrees(p)) for p in (5, 7)}
    ratios = {p: defaultdict(set) for p in rows}
    for p in rows:
        for n, M, A, h, v in rows[p]:
            for x, y in zip(h[:n], v):
                assert y % x == 0
                ratios[p][abs(x)].add(y//x)
    result = {}
    for p in rows:
        result[p] = [row[-1] for row in joint_records(p, rows[p], ratios[35//p])]
        print(p, len(rows[p]), len(result[p]))
    return result


def select(data, a, b):
    def valid(s):
        h, k, v, w, i, j = s
        return k == 0 or ((v-b*k) % 5 == 0 and (w-a*k) % 7 == 0)
    kept = {p: [row for row in data[p] if all(map(valid, row))] for p in data}
    while True:
        choices = {p: {s for row in kept[p] for s in row} for p in data}
        count = sum(map(len, kept.values()))
        for p in data:
            q = 35//p
            kept[p] = [row for row in kept[p]
                       if all(s[0] % q == 0 or s in choices[q] for s in row)]
        if sum(map(len, kept.values())) == count:
            break
    T = choices[5] | choices[7]
    # Full at five and seven, with nonzero kappa.
    for k in (1, 2, 4):
        s = 35*k, k, 7*k, 5*k, False, False
        if valid(s):
            T.add(s)
    return len(kept[5]), len(kept[7]), sorted(s for s in T if s[1])


def lines():
    data = records()
    limits = {5: (1, 5, -1), 7: (1, 7, -1)}
    hits = 0
    for a, b in product(range(1, 7), range(1, 5)):
        n, t, S = select(data, a, b)
        if not S:
            continue
        x, = [i for i in limits[5] if i % 7 == a]
        y, = [i for i in limits[7] if i % 5 == b]
        H = abs(x*y)
        e = 1 if x*y > 0 else -1
        assert S == [(H*j, e*j, e*y*j, e*x*j, False, False)
                     for j in (1, 2, 4)]
        print('line', x, y, n, t)
        hits += 1
    assert hits == 9


def neutral_terms(m, tau):
    k0 = tau * pow(m, -1, 16) % 16
    r = 16-k0
    target = r*(m*k0-tau)
    terms = []
    for d in range(2, 44101):
        if 44100 % d or d % 9 == 0 or sum(d % p == 0 for p in (3,5,7)) < 2:
            continue
        g = d & -d
        for k in range(-11,12):
            if k % (2*g) != g or (d-tau*m*k) % (16*(d//g)):
                continue
            cost = m*k*k - tau*k*d
            assert cost >= 0
            if cost == 0:
                assert d % 105 == 0
            if 0 < cost <= target:
                terms.append((cost,d,k))
    terms.sort(reverse=True)

    @lru_cache(None)
    def lists(i, budget):
        if not budget:
            return ((),)
        if i == len(terms) or budget < 0:
            return ()
        cost, d, k = terms[i]
        return lists(i+1,budget) + tuple(((d,k),)+s for s in lists(i,budget-cost))
    result = lists(0, target)
    lists.cache_clear()
    return result


@lru_cache(None)
def bound(S, modulus, r):
    best = {0: 0}
    for d, k in S:
        for value, w in list(best.items()):
            j = (value+d*k) % modulus
            best[j] = max(best.get(j,0), w+k*k)
    return best.get(r % modulus,0)


def test(m, tau):
    r = 16 - tau * pow(m, -1, 16) % 16
    counts = [0,0,0,0]
    p0 = 3 if m == 105 else 5
    W = 0
    a = 4
    for S in neutral_terms(m,tau):
        counts[0] += 1
        for j,p in enumerate((3,5,7),1):
            T = tuple((d,k) for d,k in S if d%p)
            w = bound(T,p*p if m%(p*p)==0 else p,r)
            if not w:
                break
            if p == p0:
                size = w
                g = min(d & -d for d,k in T)
            counts[j] += 1
        else:
            W = max(W, size)
            a = min(a, g)
    print('degrees',m,tau,r,*counts,W,a if W else 0)
    if not W:
        return
    if p0 == 3:
        for l in range(-2,9):
            if l % 3 and (l+3) % (a*a) == 0:
                assert (l+3)*r*r > (9-l)*W
    else:
        assert m % 25 == 0
        A = 7 if m % 49 == 0 else 1
        for l in range(-4,25):
            if (48*49*tau*A*l-7) % 5 == 0 and (l-25) % (a*a) == 0:
                assert (25-l)*r*r > (l+5)*W


if __name__ == '__main__':
    assert __debug__
    lines()
    for m in (105,525,735,3675):
        for tau in (1,-1):
            test(m,tau)

