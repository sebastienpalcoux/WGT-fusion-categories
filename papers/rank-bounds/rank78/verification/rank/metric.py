"""Verify the denominator-four obstruction at |P_2|=M_2^2=16."""
from collections import Counter
from itertools import combinations, product
from math import gcd, lcm


class Group:
    """Abelian group of order 16, indexed in lexicographic order."""
    def __init__(self, factors):
        self.factors = factors
        self.K = max(factors)
        self.points = list(product(*(range(d) for d in factors)))
        self.index = range(len(self.points))
        self.pairs = list(combinations(range(len(factors)), 2))
        self.add = [[self.points.index(tuple((a+b) % d for a, b, d in zip(x, y, factors)))
                     for y in self.points] for x in self.points]
        self.mul = [[self.points.index(tuple((r*a) % d for a, d in zip(x, factors)))
                     for x in self.points] for r in range(self.K)]
        self.order = [lcm(*(d//gcd(d, a) for d, a in zip(factors, x))) for x in self.points]
        self.orbits = sorted(set(tuple(sorted({self.mul[r][a] for r in range(1, self.K, 2)}))
                                 for a in self.index))

    def automorphisms(self):
        def extend(images, subgroup):
            if len(images) == len(self.factors):
                permutation = []
                for point in self.points:
                    value = 0
                    for a, r in zip(images, point):
                        value = self.add[value][self.mul[r][a]]
                    permutation.append(value)
                yield tuple(permutation)
                return
            d = self.factors[len(images)]
            for a in self.index:
                if self.order[a] != d or self.mul[d//2][a] in subgroup:
                    continue
                larger = {self.add[x][self.mul[r][a]] for x in subgroup for r in range(d)}
                assert len(larger) == d*len(subgroup)
                yield from extend(images+(a,), larger)
        yield from extend((), {0})

    def forms(self):
        # Quadratic exponents are taken modulo 2K, bicharacters modulo K.
        K = self.K
        D = self.factors
        diagonal = [range(0, 2*K, K//d) for d in D]
        mixed = [range(0, 2*K, 2*K//gcd(D[i], D[j])) for i, j in self.pairs]
        permutations = tuple(self.automorphisms())
        seen = set()
        for a, b in product(product(*diagonal), product(*mixed)):
            q = tuple((sum(t*u*u for t, u in zip(a, x)) +
                       sum(v*x[i]*x[j] for v, (i, j) in zip(b, self.pairs))) % (2*K)
                      for x in self.points)
            if q in seen:
                continue
            H = tuple(tuple(((q[x]+q[y]-q[self.add[x][y]]) % (2*K))//2
                            for y in self.index) for x in self.index)
            if not all(any(row) for row in H[1:]):
                continue
            isometries = []
            for perm in permutations:
                image = tuple(q[i] for i in perm)
                seen.add(image)
                if image == q:
                    isometries.append(perm)
            yield q, H, isometries

    def subsets(self, q, isometries):
        # F is a union of odd-multiple orbits, disjoint from the vacuum.
        total = Counter(q)
        if total[0] < 4:
            return
        seen = set()

        def extend(i, labels):
            if len(labels) > 8:
                return
            if i < len(self.orbits):
                yield from extend(i+1, labels)
                yield from extend(i+1, labels+self.orbits[i])
            elif len(labels) >= 5:
                F = tuple(sorted(labels))
                if F in seen:
                    return
                for perm in isometries:
                    seen.add(tuple(sorted(perm[x] for x in labels)))
                counts = total-Counter(q[x] for x in labels)
                if counts[0] >= 4 and 1 not in counts.values():
                    yield F

        assert self.orbits[0] == (0,)
        yield from extend(1, ())


def feasible(v):
    # A necessary condition on every integral vector annihilating z.
    return (15*abs(sum(v)) <= abs(v[0])+5*sum(map(abs, v[1:])) and
            (not v[0] or abs(v[0]) >= 3 or sum(x != 0 for x in v) >= 4))


def echelon(rows, columns):
    basis = {}
    for v in rows:
        for i, w in basis.items():
            if v[i]:
                v = tuple(x*w[i]-y*v[i] for x, y in zip(v, w))
                if any(v):
                    h = gcd(*v)
                    v = tuple(x//h for x in v)
                if not feasible(v):
                    return False
        if any(v):
            basis[next(i for i in columns if v[i])] = v
    return True


def obstruction(group, q, H, F):
    E = [x for x in group.index if x not in F]
    half = group.K//2
    rows = []
    for f in F:
        for phase in sorted(set(q)):
            for t in range(half):
                row = tuple(0 if q[x] != phase else
                            int(H[f][x] == t)-int(H[f][x] == t+half)
                            for x in E)
                if not feasible(row):
                    return "direct"
                if any(row):
                    rows.append(row)
    columns = list(range(len(E)))
    if not echelon(rows, columns):
        return "echelon"
    for pair in combinations(columns[1:], 2):
        first = [i for i in columns[1:] if i not in pair]
        if not echelon(rows, first+[0]+list(pair)):
            return "pair"
    raise AssertionError((group.factors, q, F))


def verify():
    count = Counter()
    nforms = 0
    for factors in ((2, 2, 2, 2), (4, 2, 2), (4, 4), (8, 2), (16,)):
        group = Group(factors)
        for q, H, isometries in group.forms():
            nforms += 1
            for F in group.subsets(q, isometries):
                count[obstruction(group, q, H, F)] += 1
    print("Metric groups", nforms, "forms", sorted(count.items()), "survivors 0")


if __name__ == "__main__":
    verify()
