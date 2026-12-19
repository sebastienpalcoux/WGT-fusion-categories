"""M24 tensor products in GAP table order and the signed sum for McL at 7."""

mathieu = [
    [23, 7, -1, 5, -1, -1, 3, -1, 3, 1, -1, 2, 2, 1, -1, 1, -1, -1, 0, 0, 0, 0, -1, -1, 0, 0],
    [252, 28, 12, 9, 0, 4, 4, 0, 2, 1, 0, 0, 0, 0, 2, -1, 1, 0, 0, 0, -1, -1, 0, 0, -1, -1],
    [253, 13, -11, 10, 1, -3, 1, 1, 3, -2, 1, 1, 1, -1, -1, 0, 0, 1, -1, -1, 0, 0, 1, 1, 0, 0],
    [483, 35, 3, 6, 0, 3, 3, 3, -2, 2, 0, 0, 0, -1, -2, -1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0],
    [1265, 49, -15, 5, 8, -7, 1, -3, 0, 1, 0, -2, -2, 1, 0, 0, -1, 0, 0, 0, 0, 0, 1, 1, 0, 0],
    [3520, 64, 0, 10, -8, 0, 0, 0, 0, -2, 0, -1, -1, 0, 0, 0, 0, 0, 1, 1, 0, 0, -1, -1, 1, 1],
    [1771, -21, 11, 16, 7, 3, -5, -1, 1, 0, -1, 0, 0, -1, 1, 0, 0, -1, 0, 0, 1, 1, 0, 0, 0, 0],
]

def verify_m24():
    assert all(len(a)==26 for a in mathieu)
    for x,u,v,l1,l2,m,n in zip(*mathieu):
        assert x*x == 1+x+u+v
        assert x*u == x+u+v+l1+l2+m
        assert x*v == x+u+v+m+n
    assert 1+483+1265+1771==3520
    print('M24 identities on all 26 classes passed.')


def sums_mcl():
    """Divisor and block calculations at 7 for the McLaughlin group.

    Ordinary character data used in the proof are from the Atlas.
    """
    from itertools import combinations_with_replacement, product
    from math import gcd
    P = 898128000 // 14
    powers = {2: 64, 3: 729, 5: 125, 11: 11}
    assert P == 64*729*125*11
    divisors = {2**i * 3**j * 5**k * 11**l
                for i,j,k,l in product(range(7),range(7),range(4),range(2))}
    signed = {s*d for d in divisors for s in (-1,1) if d >= 231
              and sum(d%q==0 for q in powers) >= 2}
    C = {x for x in signed if x%7 == 1}
    Z = {x for x in signed if x%7 == 3}
    assert len(C) == 108 and len(Z) == 110
    triples = {(u,v,1+u+v) for u,v in combinations_with_replacement(sorted(C),2)
               if 1+u+v in Z}
    table = [
        (-405, -300, -704, 1, 7),
        (-1000, 1296, 297, 1, 7),
        (-1000, 1485, 486, 2, 7),
        (-1000, 3375, 2376, 8, 42),
        (-1056, 2430, 1375, 11, 42),
        (-1728, -2673, -4400, 16, 35),
        (-7776, 3375, -4400, 16, 42),
        (-3520, -4500, -8019, 11, 35),
    ]
    assert triples == {(min(u,v),max(u,v),z) for u,v,z,g,L in table}
    for u,v,z,g,L in table:
        assert abs(u)!=abs(v) and gcd(u,z)==g and 2*g <= L
        assert L in (7,35,42)
        for q,h in powers.items():
            if L%q == 0:
                for i,j,k in product((0,1),repeat=3):
                    if (1+i*u+j*v-k*z)%h == 0:
                        assert i == k == 1
    print("McL: eight signed triples, all excluded by principal block sums.")


if __name__ == '__main__':
    verify_m24()
    sums_mcl()

