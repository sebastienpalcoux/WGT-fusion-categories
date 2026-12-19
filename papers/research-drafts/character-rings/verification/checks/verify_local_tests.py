"""Exact arithmetic for the five groups of Lie type.

Python 3.10+ standard library, run with assertions enabled.
Ordinary character data in ATLAS order are inputs to these checks.
We verify the numerical steps in the proof, including the linear inequalities
on the generators of the cone of ordinary characters. No associator, modular
data or candidate fusion ring is generated here.
"""
from itertools import combinations, combinations_with_replacement, product
from math import isqrt, gcd

# Columns 1A, 2A, 2B, 3A, 3B, 3C, 7A for Sp6(2).
rows = {
  "7": (7, -5, -1, 4, -2, 1, 0),
  "15": (15, -5, 7, 0, -3, 3, 1),
  "21a": (21, 9, -3, 6, 3, 0, 0),
  "21b": (21, -11, 5, 6, 3, 0, 0),
  "27": (27, 15, 3, 9, 0, 0, -1),
  "35a": (35, -5, 3, 5, -1, 2, 0),
  "35b": (35, 15, 11, 5, -1, 2, 0),
  "56": (56, -24, -8, 11, 2, 2, 0),
  "70": (70, -10, -10, -5, 7, 1, 0),
  "84": (84, 4, 20, -6, 3, 3, 0),
  "105a": (105, -35, 1, 15, -3, -3, 0),
  "105b": (105, 25, -7, 0, 6, 3, 0),
  "105c": (105, 5, 17, 0, 6, 3, 0),
  "120": (120, 40, -8, 15, -6, 0, 1),
  "168": (168, 40, 8, 6, 6, -3, 0),
  "189a": (189, 21, -3, 9, 0, 0, 0),
  "189b": (189, -51, -3, 9, 0, 0, 0),
  "189c": (189, -39, 21, 9, 0, 0, 0),
  "210a": (210, 50, 2, 15, 3, 0, 0),
  "210b": (210, 10, -14, -15, -6, 3, 0),
  "216": (216, -24, 24, -9, 0, 0, -1),
  "280a": (280, -40, -8, 10, 10, 1, 0),
  "280b": (280, 40, 24, -5, -8, -2, 0),
  "315": (315, -45, -21, 0, -9, 0, 0),
  "336": (336, -16, 16, 6, -6, 0, 0),
  "378": (378, -30, -6, -9, 0, 0, 0),
  "405": (405, 45, -27, 0, 0, 0, -1),
  "420": (420, 20, 4, 0, -3, 3, 0),
  "512": (512, 0, 0, -16, 8, -4, 1),
}
# Degree 7, then degrees 15, 35b, 84, 105c on all classes.
seven = (7, -5, -1, 3, -1, 4, -2, 1, 3, 1, -3, -1, 1, 2, -2, 2, 2, 0, 1, -1, -1, 0, -1, 1, 1, 0, -2, 0, 0, -1)
small_square = [
    (15, -5, 7, 3, -1, 0, -3, 3, -1, -3, 1, 3, 1, 0, -2, -2, 1, 0, 1, 1, -1, 1, 1, -1, 0, 0, 0, -2, -1, 0),
    (35, 15, 11, 7, 3, 5, -1, 2, -1, 5, 1, 3, 1, 0, 3, -1, -1, 1, 0, 2, 0, 0, -1, 1, -1, 0, -1, 1, -1, 0),
    (84, 4, 20, 4, 4, -6, 3, 3, 4, 0, 0, 4, 0, -1, -2, 2, -1, -2, 1, -1, 1, 0, 0, 0, 0, -1, 0, 0, 1, -1),
    (105, 5, 17, -3, -7, 0, 6, 3, -3, 3, -1, 1, -1, 0, 2, 2, 2, 0, -1, -1, -1, 0, 1, -1, 0, 0, 0, 2, 0, 0),
]

def signed(n, p, residue):
    small = {d for d in range(1, isqrt(n)+1) if n % d == 0}
    factors = (2,3,5,7)
    return [x for d in sorted(small | {n//d for d in small})
            if sum(d % q == 0 for q in factors) > 1
            for x in (d, -d) if x % p == residue]


def check_other_groups():
    # PSU4(3).
    A = [x for x in signed(466560,7,1) if abs(x)>=21]
    Z = [x for x in signed(466560,7,3) if abs(x)>=640]
    assert [x for x in A if x%2] == [-405]
    assert [x for x in A if x%3] == [-160]
    assert [x for x in Z if x%2] == [-1215]
    assert [x for x in Z if x%3] == [640]
    assert not {1+x+y for x in A for y in A}.intersection(Z)
    # G2(3).
    assert {7*3**a%13 for a in range(1,7)} == {7,8,11}
    assert [7*2**a for a in range(1,7)
            if 7*2**a%13 in (1,2,11,12)] == [14,28]
    assert 4245696//5832 == 728 and 14**2 < 728 and 28**2 < 1+3*728
    # PSL4(3).
    assert {5*3**a%13 for a in range(1,7)} == {2,5,6}
    # PSL5(2).
    A = [x for x in signed(322560,31,1) if abs(x)>=30]
    assert A == [-30,63,280,-960,2016,8960,64512]
    assert 315%31 == 5 and 322560%157
    assert 30*315 < 322560 and 2*gcd(30,315) < 31
    print('PSU4(3), G2(3), PSL4(3) and PSL5(2) arithmetic passed.')


def check_small_square():
    assert all(len(row) == 30 for row in small_square)
    assert all(a*a == 1+b+c+d for a,b,c,d in zip(*small_square))
    terms = [1,35,84,105]
    assert sorted(sum(x) for k in range(1,5) for x in combinations(terms,k)
                  if not sum(x)%63 or not sum(x)%224) == [189,224]
    print('Sp6(2) tensor square passed.')


def check_signed_sums():
    P = 207360
    A = signed(P,7,1)
    assert [x for x in A if x%2] == [15,-405]
    C = [x for x in A if abs(x) not in (6,15,20) and
         (abs(x)>512 or gcd(405,x)>3)]
    assert C == [36,-90,120,-160,162,-216,288,-405,540,-720,960,-1280,
                 1296,-1728,2304,-3240,4320,-5760,7680,10368,-13824,-25920,34560,-207360]
    assert all(P%((404-x)//2) for x in C if x%2==0)
    answers = [t for t in combinations_with_replacement(C,5) if sum(t)==404]
    assert answers == [
        (36,120,120,-160,288),
        (36,-160,-216,-216,960),
        (36,-160,288,-720,960),
        (36,-160,960,1296,-1728),
        (-90,-90,-160,-216,960),
        (120,120,-160,162,162),
        (120,120,-160,-216,540),
        (120,540,-1280,-1280,2304),
        (-160,162,162,-720,960),
        (-160,-216,540,-720,960),
        (-160,540,960,2304,-3240)]
    for terms in answers:
        if -160 not in terms:
            assert terms == (120,540,-1280,-1280,2304)
            continue
        assert terms.count(-160) == 1
        assert all((1-405+sum(y))%512 for j in range(5)
                   for y in combinations([x for x in terms if x != -160],j))
    assert all((1+39*i+36*j+16*k)%81 for i,j,k in
               product(range(2), range(2), range(3)))
    print('Sp6(2) signed sums and residue calculations passed.')


def check_inequalities():
    assert len(rows) == 29
    assert sum(x*x for x in seven) == 154
    assert 4*11**2 > 3*154
    assert sum(r[0]**2 for r in rows.values()) + 1 == 1451520
    for n,(d,a,h,u,b,c,t) in rows.items():
        m = int(n=='7')
        assert 3*u <= d+5*m and 7*b <= d
        assert d+3*a+3*u >= 0 and d-3*a+3*u > 0
        assert (d+3*a+3*u == 0) == (n == '15')
        assert 5*d-9*a+40*b >= 0 and 13*d+9*a-54*u+50*b+270*m >= 0
        assert (5*d-9*a+40*b == 0) == (n in ('7','15','27','35b','120'))
        if 5*d-9*a+40*b == 0:
            assert (u-b-t)%2 == 0
        assert 21*c <= d+27*t-7*b and d-81*t-3*u-b+21*c >= 0
        assert (d-81*t-3*u-b+21*c == 0) == (n in ('15','21a','21b','105a','120'))
    assert 13*540-9*180-54*135-50*27+270*10 < 0
    assert 5*540-9*180-40*27 == 0
    assert all(h%36 for h in (-52,92,76))
    print('All Sp6(2) character inequalities and equality cases passed.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so that assertions are active.')
    check_other_groups()
    check_small_square()
    check_signed_sums()
    check_inequalities()

