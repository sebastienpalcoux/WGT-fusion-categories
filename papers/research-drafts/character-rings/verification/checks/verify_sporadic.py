"""Integer checks for the first three Mathieu groups and the first two Janko groups.

Run with Python 3.10+ and assertions enabled. No external package is needed.
The inputs are the short pieces of ordinary character data used by the paper.
This checks arithmetic only. It neither finds fusion categories nor verifies
the general categorical lemmas.
"""
from itertools import combinations_with_replacement as multisets
from math import gcd, isqrt, prod


def divisors(n):
    small = {d for d in range(1, isqrt(n) + 1) if n % d == 0}
    return sorted(small | {n // d for d in small})


def signed(n, p, residue):
    # For the specified n all prime divisors belong to (2, 3, 5, 7).
    assert prod(q ** max(i for i in range(25) if n % q**i == 0)
                for q in (2, 3, 5, 7)) == n
    return [x for d in divisors(n) if sum(d % q == 0 for q in (2, 3, 5, 7)) >= 2
            for x in (d, -d) if x % p == residue]


def sums(L, count, total):
    return [x for x in multisets(L, count) if sum(x) == total]


def mathieu():
    # M11
    assert [abs(x) for x in signed(144, 5, 1)] == [6, 24, 36, 144]
    assert [x for x in signed(720, 11, 5) if not x % 5] == [60, 720]
    m = [x for x in signed(720, 11, 1) if not x % 5]
    assert m == [-10, 45, -120] and sums(m, 3, -85) == [tuple(m)]
    # M12
    z = [x for x in signed(8640, 11, 5) if abs(x) >= 16]
    assert z == [60, -72, -160, 192, -270, 720, -864, 8640]
    m = [x for x in signed(8640, 11, 1) if abs(x) > 12]
    assert m == [45, -54, -120, 144, 320, 540, -1440, 1728]
    n = signed(8640, 11, 2)
    assert n == [-20, 24, 90, -108, -240, 288, 1080, -2880]
    assert not any(1 + 2*y in z for y in n)
    assert sorted({a+b for a, b in multisets(m[1:], 2)}) == [
        -2880, -1560, -1494, -1296, -1120, -900, -240, -174, -108,
        24, 90, 200, 266, 288, 420, 464, 486, 640, 684, 860,
        1080, 1608, 1674, 1872, 2048, 2268, 3456]
    assert [(s, x) for s in z for x in sums(m, 4, s-1)] == [
        (192, (45, -54, -120, 320))]
    assert [h for h in range(6) if (2*h-1) % 5 == 0] == [3]
    assert 2*(25-(2**2+3**2+2**2+2**2)) < 25-5*2
    # M22
    assert [d for d in divisors(315) if d >= 280] == [315]
    assert 315 % 11 not in (5, 6)
    assert [d for d in divisors(315) if d % 11 in (1, 10)] == [1, 21, 45]
    assert 443520 // 384 > 21**2
    print('M11, M12 and M22 arithmetic passed.')


def first_janko():
    data = {
        7: [(120, 1, 1), (132, -1, 3), (264, -2, 6), (330, 1, -2), (660, 2, -4)],
        11: [(56, 1, 3), (120, -1, 1), (140, -3, -2), (210, 1, -3), (420, 2, -6)]}
    for p, expected in data.items():
        b = isqrt(p-1)
        assert [(d, a, w) for d in divisors(9240 // p) if d >= 56
                for a in range(-b, b+1) if (a-d) % p == 0
                for w in range(-6, 7) if (w+3*d) % 19 == 0] == expected
    assert not sums([56, 76, 77, 120, 133], 2, 140)
    assert 120*56 < 9240 and 2*gcd(120, 56) < 19
    print('J1 arithmetic passed.')


def tensor_square():
    # ATLAS class order, sums over conjugate pairs for 14, 21, 70 and 224.
    components = {
       1: [1]*21,
       14: [28,-4,4,10,-2,4,3,3,3,3,2,-2,0,0,-1,-1,1,1,-2,0,0],
       21: [42,10,-6,6,0,2,7,7,2,2,-2,0,0,-2,-1,-1,0,0,2,1,1],
       36: [36,4,0,9,0,4,-4,-4,1,1,1,0,1,0,0,0,-1,-1,1,-1,-1],
       63: [63,15,-1,0,3,3,3,3,-2,-2,0,-1,0,1,-1,-1,0,0,0,0,0],
       70: [140,-20,-4,14,2,4,5,5,0,0,-2,2,0,0,1,1,0,0,-2,-1,-1],
       90: [90,10,6,9,0,-2,5,5,0,0,1,0,-1,0,1,1,0,0,1,-1,-1],
       160: [160,0,4,16,1,0,-5,-5,0,0,0,1,-1,0,-1,-1,0,0,0,1,1],
       224: [448,0,-8,16,-2,0,-2,-2,-2,-2,0,-2,0,0,2,2,0,0,0,1,1],
       288: [288,0,4,0,-3,0,3,3,-2,-2,0,1,1,0,-1,-1,0,0,0,0,0]}
    assert all(len(v) == 21 for v in components.values())
    assert [v**2 for v in components[36]] == list(map(sum, zip(*components.values())))
    assert [v[3]*k//v[0] for k, v in components.items()] == [1,5,3,9,0,7,9,16,8,0]
    assert all(d % 315 for d in (63, 288, 351))
    assert 2*560 <= 36**2 < min(3*560, 2016)
    print('J2 tensor square passed.')

def second_janko():
    # Remainders in the small restrictions lemma.
    assert [h for h in range(14) if (h-2) % 5 == 0] == [2,7,12]
    for h, pair in zip((2,7,12), ((1,2), (1,1), (1,0))):
        assert [(j, k) for j in range(10) for k in range(3)
                for m in range(4) if 14*h+21*j+70*k+63*m == 189] == [pair]
    assert [2 + 3*h + 2 for h in (2,7,12)] == [10,25,40]
    assert [sorted(u) for r in range(1,6) for u in sums([14,21,70],r,70)
            if (u.count(70)-u.count(14)) % 2 == 0] == [[14,14,21,21]]
    assert [abs(x) for x in signed(86400,7,1) if x % 2] == [15,225]
    assert 225*384 == 86400 and gcd(225,384) == 3
    C = [x for x in signed(86400,7,1) if abs(x) not in (6,15,20,36,48,50,384)]
    assert C == [-90,120,-160,-216,225,288,-300,400,540,-720,960,-1350,
                 -1728,1800,-2400,3200,4320,-5760,-10800,14400,-86400]
    assert [x for x in C if x % 2 == 0 and 86400 % (113+x//2) == 0] == [-216]
    assert (2520*5//225) % 3 == 2 and (2520*6//90) % 3 == 0
    remaining = {
        225:[(-160,-216,225,-300)],
        288:[],
        -720:[(-90,-160,-216,960),(-90,-216,400,400),(-90,-216,-2400,3200)],
        1800:[(-160,-216,-300,-1350)],
        -5760:[],
        14400:[]}
    assert [x for x in C if x != -90 and x % 9 == 0 and x % 27] == list(remaining)
    for c, rows in remaining.items():
        assert sums(C, 4, -226-c) == rows
        for rest in rows:
            terms = (225,c)+rest
            if c == -720:
                assert [x % 27 for x in terms if x != -90 and x % 9 == 0
                        and x % 27] == [9,9]
            else:
                assert [x for x in terms if x % 32 == 0] == [-160]
                assert (-160) % 128 and (16800//160) % 2
    print('J2 degree arithmetic passed.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so that assertions are active.')
    mathieu()
    first_janko()
    tensor_square()
    second_janko()

