"""Neutral degree 36 with no cutoff on v_5, using Lemma f15:bounds.

Run with Python 3 and assertions enabled. The J positions are ordered
by nondecreasing 5-height. Equal heights retain all orderings.
"""
from functools import lru_cache
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def first(m, s):
    a = 4+s*(m-12)
    partners = [r for u in range(1, 12) for r in (2*5**u, -2*5**u)
                if (s+2*r) % 3 == 0]
    signed = [k*3**i for i in (1, 2, 3) for k in (-1, 1)]
    assignments = list(product(range(m) if m == 3 else (-1,), repeat=3))
    for x in range(1, 3):
        for y in range(x, 6):
            for z in range(y, 9):
                for h in product(signed, repeat=3):
                    J = tuple(d*5**u for d, u in zip(h, (x, y, z)))
                    for t in assignments:
                        choices = []
                        for i in range(m):
                            u = s+36*(s-1)+sum(-d if q == i else d
                                                for d, q in zip(J, t))
                            choices.append([r for r in partners if (u+2*r) % 288 == 0])
                            if not choices[-1]:
                                break
                        else:
                            for R in product(*choices):
                                if (a-8+144*s*m+2*sum(R)+sum(J)) % 128 == 0:
                                    yield R, J


@lru_cache(None)
def lift_partner(r, singleton, J):
    # Absorb omission of any J outside P5 into a zero coefficient.
    values = (-5, -3, -1, 0, 1, 3, 5) if singleton else range(-6, 7)
    return any((145+dot(c, J)) % (abs(r)//2) == 0
               for c in product(values, repeat=len(J)))


def three():
    n = passed = 0
    for R, J in first(3, 1):
        n += 1
        odd = tuple(j for j in J if j % 9 == 0)
        if all(lift_partner(r, R.count(r) == 1, odd) for r in R):
            passed += 1
    print(3, 1, n, passed, '-')
    assert (n, passed) == (792, 0)


def one(s):
    n = passed = survived = 0
    for (r,), J in first(1, s):
        n += 1
        has_partner = has_last = False
        for C in product((-3, -1, 1, 3), repeat=3):
            b = 4-5*s-sum(C)
            if b % 4 or (b-4)**2 + 4*dot(C, C) != 76:
                continue
            if (290+2*dot(C, J)+(b-8)*r) % (64*r):
                continue
            has_partner = True
            i = max(range(3), key=lambda k: abs(J[k]))
            for a, h in product(range(-12, 17), repeat=2):
                # Sum determines the third entry. The norm bound tests it.
                D = (a, h, 4-5*s-4*C[i]-a-h)
                u = 128+8*D[i]-17-4*C[i]**2-dot(D, D)
                if u < 0 or (J.count(J[i]) == 1 and u):
                    continue
                if (145+2*r*C[i]+dot(D, J)-8*J[i]) % (128*J[i]) == 0:
                    has_last = True
        passed += has_partner
        survived += has_last
    print(1, s, n, passed, survived)
    assert (n, passed, survived) == {1: (587, 59, 0), -1: (673, 20, 0)}[s]


if __name__ == '__main__':
    assert __debug__
    print('m kappa first after_partner after_odd_row')
    one(1)
    one(-1)
    three()
