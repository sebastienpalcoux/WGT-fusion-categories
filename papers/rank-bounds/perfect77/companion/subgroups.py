"""Optional subgroup checks for Sections 11, 12 and 16 of Perfect.tex.

Python 3.10+, standard library only. See SUBGROUPS.md for conventions.
"""

from itertools import permutations


def check(label, actual, expected):
    if actual != expected:
        raise ValueError(f"{label}: got {actual}, expected {expected}")


def alternating(n):
    for p in permutations(range(n)):
        if sum(x > y for i, y in enumerate(p) for x in p[:i]) % 2 == 0:
            yield p


def gl32():
    # Images of the ordered basis 1,2,4 on the seven nonzero binary vectors.
    for a, b, c in permutations(range(1, 8), 3):
        if c != (a ^ b):
            yield tuple(x-1 for x in (a, b, a^b, c, a^c, b^c, a^b^c))


class Group:
    def __init__(self, elements):
        self.perm = sorted(elements)
        index = {p: i for i, p in enumerate(self.perm)}
        self.G = range(len(index))  # identity has index zero
        self.mul = [[index[tuple(p[i] for i in q)] for q in self.perm]
                    for p in self.perm]
        # self.conj[x][y] = x^-1 y x
        inverse = [row.index(0) for row in self.mul]
        self.conj = [[self.mul[inverse[x]][z[x]] for z in self.mul]
                     for x in self.G]
        self.order = [len(self.generate([x])) for x in self.G]

    def generate(self, generators):
        queue, known = [0], {0}
        for x in queue:
            for y in generators:
                z = self.mul[x][y]
                if z not in known:
                    queue.append(z)
                    known.add(z)
        return frozenset(known)

    def classes(self):
        unseen = set(self.G) - {0}
        while unseen:
            x = min(unseen, key=lambda y: (self.order[y],
                    sum(i != j for i, j in enumerate(self.perm[y])), y))
            cl = {row[x] for row in self.conj}
            yield x, cl
            unseen -= cl

    def subgroups(self):
        # Every larger subgroup is reached by adjoining elements. Conjugate
        # parents give conjugate children. One x per xH suffices for <H,x>.
        one = frozenset([0])
        queue, seen = [(one, ())], {one}
        for H, gens in queue:
            yield H
            outside = set(self.G) - H
            while outside:
                x = min(outside)
                outside.difference_update(self.mul[x][h] for h in H)
                child = self.generate(gens + (x,))
                if child not in seen:
                    queue.append((child, gens + (x,)))
                    seen.update(frozenset(row[h] for h in child) for row in self.conj)
        self.total = len(seen)

    def fixed(self, H, test):
        # Count xH for which every element of test fixes xH by left translation.
        num = sum(all(row[y] in H for y in test) for row in self.conj)
        check("cosets", num % len(H), 0)
        return num // len(H)


# A6. The last two input columns are the lower bounds in the manuscript.
# type  f2 f3a+f3b f4 f5 z  h  w
A6 = """
1      0 0 0 0 0 1 1
C2     4 0 0 0 0 2 4
C3     0 6 0 0 0 3 9
C4     2 0 2 0 0 4 16
V4     6 0 0 0 0 1 4
C5     0 0 0 2 0 5 25
S3     4 3 0 0 0 3 8
D8     5 0 1 0 0 2 10
P      0 8 0 0 4 1 9
D10    4 0 0 1 0 4 16
A4     2 6 0 0 0 3 10
P:C2   4 4 0 0 2 2 8
S4     3 3 1 0 0 3 13
P:C4   2 2 2 0 1 4 18
A5     2 3 0 1 0 4 18
A6     1 2 1 1 1 4 22
"""
# A5. Columns give f2, f3, f5 and the unsigned four-group count.
A5 = dict(zip("1 C2 C3 V4 C5 S3 D10 A4 A5".split(), [
    (0,0,0,0), (2,0,0,0), (0,2,0,0), (3,0,0,3), (0,0,2,0),
    (2,1,0,0), (2,0,1,0), (1,2,0,1), (1,1,1,1)]))
# L2(7). Columns give f2, f3, f4 and f7 for the indicated stabilizers.
L27 = {"C4": (2,0,2,0), "D8": (5,0,1,0), "S4": (3,1,1,0),
       "C7": (0,0,0,3), "C7:C3": (0,2,0,1)}


def type_name(group, H):
    # Identify the small subgroups by presentations and order.
    n, order = len(H), group.order
    if n == len(group.G):
        return {60: "A5", 168: "L2(7)", 360: "A6"}[n]
    if any(order[x] == n for x in H):
        return "1" if n == 1 else f"C{n}"
    if n in (4, 9, 21):  # noncyclic groups of these orders are unique
        return {4: "V4", 9: "P", 21: "C7:C3"}[n]
    if n in (18, 36):
        P = {x for x in H if order[x] in (1, 3)}
        check("normal elementary subgroup", group.generate(P), P)
        check("order of P", len(P), 9)
        # The complement generator acts by inversion (C2) or squares to
        # inversion (C4). In dimension two over F3 the latter has determinant 1.
        g = next(x for x in H if order[x] == n//9)
        s = g if n == 18 else group.mul[g][g]
        check("inversion", all(group.mul[x][group.conj[s][x]] == 0 for x in P), True)
        return f"P:C{n//9}"
    # Dihedral and spherical triangle groups, orders 6,8,10 and 12,24,60.
    name, b, c = {6: ("S3",2,3), 8: ("D8",2,4), 10: ("D10",2,5),
                  12: ("A4",3,3), 24: ("S4",3,4), 60: ("A5",3,5)}[n]
    check(name, any(order[x] == 2 and order[y] == b and order[group.mul[x][y]] == c
                    and group.generate([x, y]) == H for x in H for y in H), True)
    return name


def verify(name, group, order, heading, centralizers):
    check(name, len(group.G), order)
    classes = list(group.classes())
    check(name, [group.order[x] for x, cl in classes], [int(s[0]) for s in heading.split()])
    check(name, [order // len(cl) for x, cl in classes], centralizers)
    rows = sorted((len(H), type_name(group, H), sorted(H)) for H in group.subgroups())
    four = [H for n, label, H in rows if label == "V4"]
    check(name, len(four), 1 if name == "A5" else 2)
    table = {key: tuple(map(int, values)) for key, *values in
             (line.split() for line in A6.splitlines() if line)}
    if name == "A6":
        four.sort(key=lambda K: -sum(all(group.perm[g][i] == i for g in K)
                                    for i in range(6)))
        P, = [H for n, label, H in rows if label == "P"]
        check(name, {label for n, label, H in rows}, set(table))
    elif name == "A5":
        check(name, {label for n, label, H in rows}, set(A5))
    else:
        check(name, {label for n, label, H in rows if n < order and
                     any(group.order[h] in (4, 7) for h in H)}, set(L27))
    print(f"\n{name}   classes {heading}  centralizers {centralizers}")
    print("type   index   intersections             fixed cosets           V4 fixed"
          + ("  P fixed" if name == "A6" else ""))
    count = 0
    for n, label, members in rows:
        H = set(members)
        index = order // n
        inter = [len(H & cl) for x, cl in classes]
        f = [group.fixed(H, [x]) for x, cl in classes]
        check(label, [n*t for t in f], [a*b for a,b in zip(inter, centralizers)])
        check(label, f[-1], f[-2])
        v = [group.fixed(H, K) for K in four]
        z = group.fixed(H, P) if name == "A6" else ""
        print(f"{label:6} {index:5}   {str(inter):25} {str(f):22} {str(v):9} {z}".rstrip())
        if name == "A6":
            a, b, c, d, e, _ = f
            h, w = table[label][-2:]
            check(label, (a, b+c, d, e, z), table[label][:5])
            check(label, 2*h + a + 2*(b+c) + 11*d + 20*e, 2*w)
            if z:
                check(label, (b, c), (z, z))
            else:
                check(label, b*c, 0)
        elif name == "A5":
            check(label, (*f[:-1], *v), A5[label])
        elif n < order and (f[2] or f[3]):
            check(label, tuple(f[:-1]), L27[label])
        if label == "V4":
            check(label, sorted(v), [3] if name == "A5" else [0, 6])
        if label == "D8":
            check(label, v, [3,3])
        normalizer = n * group.fixed(H, H)
        count += order // normalizer
    check("orbit-stabilizer total", count, group.total)
    print(f"{name}: {count} subgroups in {len(rows)} conjugacy classes.")


if __name__ == "__main__":
    verify("A6", Group(alternating(6)), 360, "2 3a 3b 4 5a 5b", [8,9,9,4,5,5])
    verify("A5", Group(alternating(5)), 60, "2 3 5a 5b", [4,3,5,5])
    verify("L2(7)", Group(gl32()), 168, "2 3 4 7a 7b", [8,3,4,7,7])
    print("PASS. All subgroup checks agree with the manuscript tables.")
