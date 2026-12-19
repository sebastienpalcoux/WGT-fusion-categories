"""Two character-ring calculations for Suz and ON.

This program checks the integer computations, using Python 3.11 or newer
with no third-party packages. It does not test associators or construct
modular data. The categorical arguments and the source identification
of the ordinary character tables are separate from this arithmetic.

Input from the GAP Character Table Library, ordinary tables Suz and ON.
For each table we give the Galois orbits of nontrivial rows, the orbits
of classes (both in one-based indexing), centralizer orders, and sums
of characters in each row orbit at one class in each column orbit.
"""
from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction
from itertools import product, combinations, combinations_with_replacement as pairs
from math import prod, gcd, lcm, isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

factors = {
    "Suz": {2:13, 3:7, 5:2, 7:1, 11:1, 13:1},
    "ON":  {2:9, 3:4, 5:1, 7:3, 11:1, 19:1, 31:1},
}
# For a self-centralizing Sylow prime, k, r, minima at +1 and -1,
# exceptional degree and exceptional sign.
local = {
    "Suz": {11:(1,10,364,780,0,0), 13:(2,6,133056,5940,93555,-1)},
    "ON": {11:(1,10,58653,10944,0,0), 19:(3,6,85064,116963,207360,-1),
           31:(2,15,10944,26752,13376,1)},
}

def residue(x,p):
    return (x+p//2)%p - p//2

def sign(x):
    return 1 if x>0 else -1

def part(x,q):
    v = 1
    while x%q==0:
        v *= q
        x //= q
    return v

@cache
def divisors(name,p):
    # Omit prime powers and one, as the center is assumed simple.
    A = [(q,e) for q,e in factors[name].items() if q!=p]
    return sorted(prod(q**j for j,(q,e) in zip(I,A))
                  for I in product(*(range(e+1) for q,e in A))
                  if sum(i!=0 for i in I)>=2)

def check_table(name):
    rows,cols,f,T = data[name]
    assert sorted(i for R in rows for i in R)==list(range(2,2+sum(map(len,rows))))
    assert sorted(j for C in cols for j in C)==list(range(1,1+sum(map(len,cols))))
    assert len(cols)==len(f)==len(rows)+1==len(T)+1
    assert prod(q**e for q,e in factors[name].items())==f[0]
    assert sum(a[0]**2//len(b) for a,b in zip(T,rows))==f[0]-1
    assert sum(len(c)*f[0]//s for c,s in zip(cols,f))==f[0]
    U = [[1]*len(f)] + T
    for i,row in enumerate(U):
        assert len(row)==len(f)
        for j in range(i+1):
            g = sum(Fraction(len(c)*a*b,h)
                    for a,b,c,h in zip(row,U[j],cols,f))
            assert g == (len(([(1,)]+rows)[i]) if i==j else 0)
    for p,(k,r,lo,hi,B,s) in local[name].items():
        col = f.index(p)
        assert len(cols[col])==k and k*r==p-1
        pairs0 = [(a[0]//len(b),Fraction(a[col],len(b))) for a,b in zip(T,rows)]
        def lowest(t):
            vals = [n for n,y in pairs0 if y==t]
            if s==-t:
                vals.append(k*B)
            return min(vals)
        assert lo==lowest(1) and hi==lowest(-1)
        if k>1:
            assert [(n,y) for n,y in pairs0 if y.denominator>1]==[(B,Fraction(-s,k))]


data = {}
data['ON'] = (
    [(2,), (3, 4), (5, 6), (7,), (8,), (9,), (10,), (11,), (12,), (13,), (14,), (15,), (16, 17), (18,), (19,), (20,), (21, 22), (23, 24), (25,), (26, 27, 28), (29, 30)] ,
    [(1,), (2,), (3,), (4,), (5,), (6,), (7,), (8,), (9,), (10,), (11,), (12,), (13,), (14,), (15,), (16, 17), (18, 19), (20, 21), (22, 23, 24), (25, 26), (27, 28), (29, 30)] ,
    [460815505920, 161280, 3240, 80640, 256, 180, 72, 1372, 49, 32, 32, 20, 11, 36, 28, 45, 16, 16, 19, 20, 28, 31] ,
    [
        [10944, 64, 9, 64, 0, -1, 1, 17, 3, 0, 0, -1, -1, 1, 1, -1, 0, 0, 0, -1, 1, 1],
        [26752, -128, 22, 128, 0, 2, -2, -2, -2, 0, 0, 2, 0, 2, -2, 2, 0, 0, 0, -2, 2, -1],
        [51832, -72, -8, 40, 8, 2, 0, -10, 4, 0, 0, -2, 0, 4, -2, 2, 0, 0, 0, 0, -2, 0],
        [26752, 128, 22, 0, 0, 2, 2, -2, -2, 0, 0, -2, 0, 0, 2, 2, 0, 0, 0, 0, 0, -1],
        [32395, 75, -5, 35, 3, 0, 3, 6, -1, 3, -1, 0, 0, -1, -2, 0, 1, -1, 0, 0, 0, 0],
        [32395, 75, -5, 35, 3, 0, 3, 6, -1, -1, 3, 0, 0, -1, -2, 0, -1, 1, 0, 0, 0, 0],
        [37696, -64, 31, -64, 0, 1, -1, 15, 1, 0, 0, 1, -1, -1, -1, 1, 0, 0, 0, 1, -1, 0],
        [52668, 92, 18, 20, 4, -2, 2, -7, 0, 0, 0, 2, 0, 2, 1, -2, 0, 0, 0, 0, -1, -1],
        [58311, 71, -9, 71, 7, 1, -1, 1, 1, -1, -1, 1, 0, -1, 1, 1, -1, -1, 0, 1, 1, 0],
        [58311, 71, -9, -1, -1, 1, -1, 1, 1, 3, -1, 1, 0, -1, 1, 1, -1, 1, 0, -1, -1, 0],
        [58311, 71, -9, -1, -1, 1, -1, 1, 1, -1, 3, 1, 0, -1, 1, 1, 1, -1, 0, -1, -1, 0],
        [58653, -35, 9, -35, -3, 8, 1, 0, 0, 1, 1, 0, 1, 1, 0, -1, -1, -1, 0, 0, 0, 1],
        [129580, 140, -20, -140, 4, 0, -4, 24, -4, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0],
        [85064, -56, 14, -56, 8, -1, -2, 0, 0, 0, 0, -1, 1, -2, 0, -1, 0, 0, 1, -1, 0, 0],
        [116963, 35, -1, 35, 3, 8, -1, 0, 0, -1, -1, 0, 0, -1, 0, -1, 1, 1, -1, 0, 0, 0],
        [143374, 14, 4, 126, -2, -1, -4, 0, 0, 2, 2, -1, 0, 0, 0, -1, 0, 0, 0, 1, 0, -1],
        [338580, 180, 0, -180, -4, 0, 0, -10, 4, 0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 2, -2],
        [351232, 0, 16, 0, 0, -8, 0, 0, 0, 0, 0, 0, 2, 0, 0, 1, 0, 0, -2, 0, 0, 2],
        [175770, 90, 0, 90, -6, 0, 0, 7, 0, -2, -2, 0, 1, 0, -1, 0, 0, 0, 1, 0, -1, 0],
        [622080, 0, 0, 0, 0, 0, 0, -24, -3, 0, 0, 0, -3, 0, 0, 0, 0, 0, 1, 0, 0, 3],
        [468160, -320, -20, 0, 0, 0, 4, 14, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, -2],
    ])

data['Suz'] = (
    [(2,), (3,), (4,), (5,), (6,), (7, 8), (9,), (10,), (11,), (12,), (13, 14), (15,), (16,), (17,), (18, 19), (20,), (21, 22), (23,), (24,), (25, 26), (27,), (28,), (29,), (30,), (31, 32), (33,), (34,), (35,), (36,), (37,), (38,), (39,), (40,), (41,), (42,), (43,)] ,
    [(1,), (2,), (3,), (4,), (5,), (6,), (7,), (8,), (9,), (10,), (11,), (12,), (13,), (14, 15), (16,), (17,), (18,), (19,), (20,), (21,), (22, 23), (24,), (25,), (26,), (27,), (28,), (29,), (30,), (31,), (32, 33), (34,), (35, 36), (37,), (38, 39), (40,), (41, 42), (43,)] ,
    [448345497600, 3317760, 161280, 9797760, 34992, 3240, 46080, 3072, 1536, 288, 1800, 300, 3456, 1296, 432, 72, 84, 192, 64, 32, 54, 40, 20, 11, 288, 72, 48, 36, 24, 13, 28, 45, 15, 18, 20, 21, 24] ,
    [
        [143, 15, -1, 35, 8, -1, 15, -1, -1, -1, 8, 3, 3, 6, 0, -1, 3, -1, 3, -1, 2, 0, -1, 0, 3, 0, -1, -1, 2, 0, -1, -1, 0, 0, 0, 0, -1],
        [364, 44, 0, -14, 13, 4, 4, -4, 8, -2, -1, 4, 2, -1, 5, 0, 0, 0, 0, 2, 1, -1, 0, 1, -2, 1, 2, -2, -1, 0, 0, -1, 1, -1, -1, 0, 0],
        [780, 12, 20, 105, -3, 6, 28, -4, 4, 0, 10, 0, 9, 3, -3, 2, 3, 4, 0, 0, 0, 2, 0, -1, 1, 1, 1, 0, -1, 0, -1, 1, 0, 0, -2, 0, 1],
        [1001, 41, 21, 56, 2, 11, 1, 9, -3, -1, 1, 1, 8, -4, 2, 3, 0, 1, 1, -1, -1, 1, 1, 0, 4, -2, 0, -1, 0, 0, 0, 1, 1, -1, 1, 0, -2],
        [3432, -24, 16, 300, 3, -6, 56, 8, 0, 0, 17, -3, 12, 3, 3, -2, 2, 0, 0, 0, 0, 1, 1, 0, -4, -1, 0, 0, -1, 0, 2, -1, 0, 0, 1, -1, 0],
        [10010, 26, -70, 560, 20, 2, 90, -6, -6, 2, 20, 0, -16, 8, -4, 2, 0, -6, 2, 2, -1, -4, 0, 0, 0, 0, 0, 2, 0, 0, 0, 2, 0, -1, 0, 0, 0],
        [5940, 180, 36, 189, 27, 0, 20, 4, 4, 0, 0, 5, -3, 9, 3, 0, -3, 4, 0, 0, 0, 0, 1, 0, 5, -1, 1, 0, 1, -1, 1, 0, -1, 0, 0, 0, 1],
        [10725, 165, -55, 330, -21, 15, 45, 5, 1, -1, 0, 0, -6, 3, 3, -1, 1, -3, -3, -1, 0, 0, 0, 0, 6, 3, -2, -1, -1, 0, 1, 0, 0, 0, 0, 1, 0],
        [12012, 300, -56, -84, 51, 6, 20, -4, 0, 2, -8, 7, 12, 3, 3, -2, 0, 0, 0, -2, 0, 0, -1, 0, -4, -1, 0, 2, -1, 0, 0, 1, 1, 0, 0, 0, 0],
        [14300, 220, 20, 125, 44, -10, -20, 12, 4, 0, 0, 0, 13, 4, 4, 2, -1, -4, 0, 0, -1, 0, 0, 0, 1, 4, 1, 0, 0, 0, -1, 0, 0, 1, 0, -1, -1],
        [30030, 462, 70, -210, 6, 6, -2, 14, 22, 2, 10, 0, -18, -6, 6, -2, 0, -2, -2, 2, 0, 2, 0, 0, -2, -2, -2, 2, 2, 0, 0, 1, 0, 0, -2, 0, -2],
        [15795, 243, 55, 0, 0, 9, 27, 3, 15, 1, -10, 0, 0, 0, 0, 1, 3, 3, -1, 1, 0, -2, 0, -1, 0, 0, 0, 1, 0, 0, -1, -1, 0, 0, 2, 0, 0],
        [18954, -54, 54, 729, 0, 0, 66, -6, -2, 0, 9, -1, 9, 0, 0, 0, -2, 2, -2, 0, 0, 1, -1, 1, -3, 0, 1, 0, 0, 0, -2, 0, -1, 0, 1, 1, -1],
        [25025, 65, 105, 455, 23, 5, -15, 1, -7, 1, 0, 0, 23, -7, -1, -3, 0, 1, 1, 1, -1, 0, 0, 0, 3, 3, -1, 1, 1, 0, 0, 0, 0, -1, 0, 0, 1],
        [50050, -510, -70, 910, 46, 10, 50, 2, 10, -2, 0, 0, -18, -6, 6, 2, 0, 2, 2, -2, -2, 0, 0, 0, -10, 2, -2, -2, 2, 0, 0, 0, 0, 0, 0, 0, 2],
        [40040, 360, 56, -406, 53, -10, 40, 8, -8, 0, 0, 5, -6, -9, -3, 2, 0, 0, 0, 0, 2, 0, 1, 0, -2, 1, -2, 0, -1, 0, 0, 0, -1, 0, 0, 0, 0],
        [100100, -380, 140, -70, 38, 20, 20, 4, -4, 0, 0, 0, -38, -2, -2, -4, 0, 4, 4, 0, -1, 0, 0, 0, 2, 2, 2, 0, -2, 0, 0, 0, 0, 1, 0, 0, -2],
        [54054, 486, -126, 189, 27, 0, -34, -10, 10, 0, 9, -1, -3, -9, 3, 0, 0, -2, 2, 0, 0, 1, -1, 0, 5, -1, 1, 0, -1, 0, 0, 0, -1, 0, 1, 0, 1],
        [64064, 64, 0, 1316, -34, -16, 64, 0, 0, 0, -1, 4, 4, -8, -2, 0, 0, 0, 0, 0, -1, -1, 0, 0, 4, -2, 0, 0, 0, 0, 0, -1, 1, 1, -1, 0, 0],
        [128700, 60, 180, -90, -90, 0, -20, 28, 4, 0, 0, 0, 6, 6, 6, 0, -2, -4, 4, 0, 0, 0, 0, 0, -2, -2, -2, 0, -2, 0, -2, 0, 0, 0, 0, 1, 2],
        [66560, 0, 64, 896, 32, 5, 0, 0, 0, 8, 0, -5, 0, 0, 0, 1, -3, 0, 0, 0, 2, 0, -1, -1, 0, 0, 0, -1, 0, 0, 1, 0, 1, 0, 0, 0, 0],
        [75075, 195, 35, -525, 15, 15, 35, 19, 3, -1, 0, 0, 3, -3, -9, -1, 0, -5, -1, -1, 0, 0, 0, 0, -1, -1, 3, -1, 1, 0, 0, 0, 0, 0, 0, 0, 1],
        [79872, 0, 128, 384, -48, 6, 0, 0, 0, 0, -8, 2, 0, 0, 0, 2, 2, 0, 0, 0, 0, 0, -2, 1, 0, 0, 0, 0, 0, 0, 2, 1, -1, 0, 0, -1, 0],
        [88452, 324, 56, 0, 0, 18, -36, -12, 0, 2, 7, -3, 0, 0, 0, 2, 0, 0, 0, -2, 0, -1, 1, 1, 0, 0, 0, 2, 0, 0, 0, -2, 0, 0, -1, 0, 0],
        [187110, 486, 70, 0, 0, -18, -90, 6, 6, -2, 20, 0, 0, 0, 0, -2, 0, 6, -2, -2, 0, -4, 0, 0, 0, 0, 0, -2, 0, 1, 0, 2, 0, 0, 0, 0, 0],
        [100100, 580, 0, -70, 38, 20, -20, -12, -8, -2, 0, 0, 10, 4, -2, 0, 0, 0, 0, 2, -1, 0, 0, 0, -2, -2, -2, -2, 0, 0, 0, 0, 0, 1, 0, 0, 0],
        [133056, -576, 0, -756, 54, 0, 64, 0, 0, 0, -9, -4, 12, 0, 6, 0, 0, 0, 0, 0, 0, -1, 0, 0, 4, -2, 0, 0, 0, 1, 0, 0, -1, 0, -1, 0, 0],
        [146432, 0, -64, 1280, -16, 11, 0, 0, 0, -8, -8, -3, 0, 0, 0, -1, -1, 0, 0, 0, 2, 0, 1, 0, 0, 0, 0, 1, 0, 0, -1, 1, 0, 0, 0, -1, 0],
        [163800, 600, 0, -630, -63, 0, 40, -8, -16, 0, 0, 0, -6, -3, 9, 0, 0, 0, 0, 0, 0, 0, 0, -1, -2, 1, 2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0],
        [168960, 0, 64, -384, 48, -15, 0, 0, 0, -8, 0, -5, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 1, 0, -1, 1, 0, 1, 0, 0, 1, 0],
        [189540, -540, 36, 729, 0, 0, -60, -12, 4, 0, 0, 5, 9, 0, 0, 0, 1, -4, 0, 0, 0, 0, 1, -1, -3, 0, 1, 0, 0, 0, 1, 0, -1, 0, 0, 1, -1],
        [193050, 90, -90, -945, -54, 0, 50, -6, 14, 0, 0, 0, 15, 0, -6, 0, -3, 2, 2, 0, 0, 0, 0, 0, -1, 2, -1, 0, 0, 0, 1, 0, 0, 0, 0, 0, -1],
        [197120, 512, 0, 560, 20, -16, 0, 0, 0, 0, -10, 0, -16, 8, -4, 0, 0, 0, 0, 0, -1, 2, 0, 0, 0, 0, 0, 0, 0, 1, 0, -1, 0, -1, 0, 0, 0],
        [208494, -594, 90, -729, 0, 0, 6, -18, 2, 0, 9, 4, -9, 0, 0, 0, -1, -2, -2, 0, 0, 1, 0, 0, 3, 0, -1, 0, 0, 0, -1, 0, 1, 0, 1, -1, 1],
        [243243, -405, -161, 0, 0, 9, -45, 27, -9, 1, 8, 3, 0, 0, 0, 1, 0, 3, -1, 1, 0, 0, -1, 0, 0, 0, 0, 1, 0, 0, 0, -1, 0, 0, 0, 0, 0],
        [248832, 0, -64, 0, 0, -9, 0, 0, 0, 8, -8, -3, 0, 0, 0, -1, 3, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, -1, 0, -1, -1, 1, 0, 0, 0, 0, 0],
    ])

proofs = {
    -1069376 : [
        (-1, 1, {21: 204820, 22: 952413, 26: 317471, 27: 317471, 28: 952413, 30: 317471, 31: 317471, 32: 317471, 34: 1269884, 35: 634942, 37: 634942, 38: 1269884, 40: 1269884, 42: 2539768, 43: 3, 50: 51832, 51: 90706, 55: 28861, 61: 350889}) ,
    ],
    601425 : [
        (3, 65610, {32: 486486, 35: 5328180, 37: 2027025, 39: 2027025, 41: 8918910, 42: 8918910, 43: 2837835, 46: 6891885, 49: 6891885, 50: 6891885, 51: 13783770, 53: 4864860, 54: 6891885, 55: 20270250, 56: 2432430, 57: 18648630, 59: 17837820, 60: 4864860, 61: 15405390, 62: 4864860, 64: 36486450, 65: 2432430, 67: 18243225, 68: 405405, 69: 20270250, 70: 9324315, 71: 16216200, 72: 17837820, 73: 70, 93: 1171170, 96: 294840, 102: 686070, 104: 810810, 131: 2027025, 146: 13871}) ,
        (-1, 1, {3: 21736, 27: 972972, 28: 1459458, 29: 2515590, 32: 8297289, 33: 3405402, 35: 2091375, 47: 7648641, 48: 3891888, 52: 30999969, 53: 31837806, 54: 23216193, 56: 35810775, 58: 32810778, 59: 40459419, 60: 21135114, 61: 62918856, 62: 28918890, 63: 58945887, 64: 18621603, 65: 55135080, 66: 52026975, 67: 42621579, 68: 72513441, 69: 43594551, 70: 71540469, 71: 67648581, 72: 94432338, 73: 298, 89: 2176317, 96: 6398028, 98: 486486, 104: 3864861, 107: 1945944, 124: 4864860, 128: 27999972, 130: 19891872}) ,
    ],
}

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def unit(n,i):
    return [int(i==j) for j in range(n)]

def refine(A,L,H,M):
    """Project the affine lattice onto each row using integer row operations.

    The points start as w + span_Z(B). For a congruence introduce
    a slack integer with coefficient m. Use the Euclidean algorithm
    on the coefficients, making the same unimodular operations on
    the generators. Then one parameter is determined. The remaining
    rows give all the homogeneous solutions on projection.
    """
    n = len(A[0])
    w = [0]*n
    B = [unit(n,i) for i in range(n)]
    for x,l,h,m in zip(A,L,H,M):
        if l!=h and m==1:
            continue
        if l==h:
            m = 0
        u = l-dot(w,x)
        V = B+([[0]*n] if m else [])
        p = [dot(b,x) for b in B]+([m] if m else [])
        if not any(p):
            if u!=0:
                return None
            continue
        while True:
            j = min((j for j,v in enumerate(p) if v),key=lambda j:abs(p[j]))
            others = [i for i,v in enumerate(p) if i!=j and v]
            if not others:
                break
            for i in others:
                q = p[i]//p[j]
                p[i] -= q*p[j]
                V[i] = [a-q*b for a,b in zip(V[i],V[j])]
        if u%p[j]:
            return None
        w = [a+u//p[j]*b for a,b in zip(w,V[j])]
        B = V[:j]+V[j+1:]
        # Subtract nearest multiples to keep intermediate numbers small.
        for _ in range(3):
            B.sort(key=lambda b:dot(b,b))
            for i,b in enumerate(B):
                v0 = dot(b,b)
                for c in B[i+1:]+[w]:
                    q = (2*dot(c,b)+v0)//(2*v0)
                    if q:
                        c[:] = [a-q*r for a,r in zip(c,b)]
    T = []
    for x,l,h,m in zip(A,L,H,M):
        if l==h:
            T.append((l,h,m))
            continue
        v = dot(x,w)
        step = gcd(*(dot(x,b) for b in B))
        assert (v-l)%m==step%m==0
        if not step:
            if v<l or v>h:
                return None
            T.append((v,v,1))
        else:
            l += (v-l)%step
            h -= (h-v)%step
            if l>h:
                return None
            T.append((l,h,step))
    return list(map(list,zip(*T)))


# Each entry consists of the group and any extra required principal prime.
# The one special case uses a positive sign at 13, b=0, and degree 601425.
excluded = {
    -175616:("ON",5), -1069376:("ON",7), 174592:("ON",0), -291060:("ON",7),
    -22528:("Suz",0), -102400:("Suz",0), -9450:("Suz",0), 601425:("Suz",7),
}

def bounds(x):
    name,q = excluded[x]
    rows,cols,centralizers,table = data[name]
    D = centralizers[0]
    n = abs(x)
    special = x==601425
    # Subtract the required single exceptional constituent in this case.
    off = [0]*len(cols)
    if special:
        U = next(a for a in table if a[0]==2*93555)
        assert all(a%2==0 for a,f in zip(U,centralizers) if f!=13)
        off = [a//2 if f!=13 else 0 for a,f in zip(U,centralizers)]
    left = n-off[0]
    T = [a for a in table if a[0]<=left]
    A,L,H,M = [],[],[],[]
    for j,f in enumerate(centralizers):
        row = [a[j] for a in T]
        if j==0:
            l=h=left
            m=1
        elif f in local[name]:
            if special and f==13:
                l=h=-1
            else:
                l=h=residue(n,f)-off[j]
            m=1
        else:
            u=D//f
            m=n//gcd(n,u)
            if q and (u//gcd(n,u))%q:
                m *= q
            lim=isqrt((f*f-1)//(2 if special else 1))
            h=lim-(lim-n)%m-off[j]
            l=-lim+(n+lim)%m-off[j]
        A.append(row)
        L.append(l)
        H.append(h)
        M.append(m)
    for i,r in enumerate(T):
        A.append(unit(len(T),i))
        L.append(0)
        H.append(left//r[0])
        M.append(1)
    while True:
        if any(l>h for l,h in zip(L,H)):
            return None
        t=refine(A,L,H,M)
        if t is None:
            return None
        if t==[L,H,M]:
            break
        L,H,M=t
    return A+[[-b for b in row] for row in A], L+[-v for v in H], M*2


def verify(x):
    S=bounds(x)
    if S is None:
        assert x not in proofs
        print(x,"empty lattice projection")
        return
    rows,lower,step=S
    proof=proofs[x]
    k=len(rows)
    assert len(lower)==len(step)==k
    for i,(j,v,w) in enumerate(proof):
        assert all(isinstance(a,int) and a>0 for a in w.values())
        assert all(0<=h<=k for h in w)
        # 0 >= b > 0 follows from the weighted sum of the lower bounds.
        if j<0:
            assert i==len(proof)-1 and k not in w
        else:
            assert 0<=j<k and k in w
            assert v>lower[j] and (v-lower[j])%step[j]==0
            rows.append([-a for a in rows[j]])
            lower.append(step[j]-v)
        for r in range(len(rows[0])):
            assert sum(a*rows[h][r] for h,a in w.items())==0
        assert sum(a*lower[h] for h,a in w.items())>0
        if j>=0:
            rows.pop()
            lower.pop()
            lower[j]=v
    assert proof[-1][0]==-1
    print(x,"passed",len(proof)-1,"cuts and a final contradiction")



def single_terms(name,p):
    k,r,plus,minus,B,sigma = local[name][p]
    Dp = divisors(name,p)
    C,Z = {},{}
    for v in range(1,isqrt(r-1)+1):
        C[v] = [x for d in Dp for x in (d,-d) if x%p==v and
                (x>=plus*v or x<=-minus*v)]
    if k>1:
        for b in range(0 if k==2 else -r,r+1):
            if 2*b+k*b*b>r-1:
                continue
            Z[b] = []
            for d in Dp:
                for z in (d,-d):
                    if (z-r*(1+k*b))%p:
                        continue
                    # Subtract one exceptional constituent or its k-1 complements.
                    num = 1 if sign(z)==sigma else k-1
                    extra = -sign(z)*(b+int(sign(z)!=sigma))
                    cost = extra*plus if extra>=0 else -extra*minus
                    if d>=num*B+cost:
                        Z[b].append(z)
    return C,Z

def tables(name,p):
    k,r = local[name][p][:2]
    C,Z = single_terms(name,p)
    other = {}
    for q in local[name]:
        if p==q:
            continue
        h,f = local[name][q][:2]
        cq,zq = single_terms(name,q)
        # Labels constant at q and special at q have disjoint residues here.
        u = {abs(x):sign(x)*v for v,R in cq.items() for x in R}
        w = {abs(x):-sign(x)*(1+h*b) for b,R in zq.items() for x in R}
        assert not (u.keys() & w.keys())
        other[q] = (h,f,u,w)
    def admissible(d,special):
        n=abs(d)
        for q,(h,f,u,w) in other.items():
            if n%q==0:
                continue
            if n in u and (k if special else 1)*u[n]**2<f:
                continue
            if not special and n in w and h*residue(d,p)**2<r:
                continue
            return False
        return True
    for v in C:
        C[v] = [x for x in C[v] if admissible(x,False)]
    for b in Z:
        Z[b] = [x for x in Z[b] if admissible(x,True)]
    return C,Z,other

def overlaps(p,k,b,z,C,other):
    # For each of 11 and (when present) 31, match the exact signed
    # overlap with the p column and check the remaining squared norm.
    for q,(h,f,u,w) in other.items():
        req = -1
        left = f-1
        if z%q:
            v = u[abs(z)]
            req += (1+k*b)*sign(z)*v
            left -= k*v*v
        special = False
        for x,times in Counter(C).items():
            n = abs(x)
            if n%q==0:
                continue
            t = residue(n,p)
            if n in w:
                if special or times!=h:
                    return False
                special = True
                a = (abs(w[n])-1)//h
                req -= w[n]*t
                left -= 2*a+h*a*a
            else:
                req -= times*u[n]*t
                left -= times*u[n]**2
        if left<0 or req:
            return False
    return True

def coefficients(p,k,T,Z,other):
    # The primary primes have r=6. With shapes 1^4 and 1^5 use
    # pair sums, choosing one extra term in the latter shape.
    @cache
    def ok(x,y):
        return 2*gcd(x,y)>p*prod(q for q in other if x%q and y%q)
    A = sorted(T[1])
    B = defaultdict(list)
    for x,y in pairs(A,2):
        if ok(x,y):
            B[x+y].append((x,y))
    for b,R in Z.items():
        size=5-2*b-k*b*b
        for z in R:
            target=(1+k*b)*z-1
            if size<=1:
                if size==0 and not target:
                    yield b,z,()
                if size==1 and target in A and ok(z,target):
                    yield b,z,(target,)
                continue
            assert size in (4,5)
            if size==4:
                if not target%2 and target//2 in T[2] and ok(z,target//2):
                    yield b,z,(target//2,)
            else:
                for y in T[2]:
                    t=target-2*y
                    if t in A and ok(y,t) and ok(z,y) and ok(z,t):
                        yield b,z,(y,t)
            # If target is odd choose a least odd term. Otherwise
            # use the least term. This counts a multiset once.
            singles = [n for n in A if ok(n,z) and (not target%2 or n%2)]
            for n in (singles if size==5 else [0]):
                for i,xy in B.items():
                    j=target-n-i
                    if i>j or j not in B:
                        continue
                    for x,y in xy:
                        if not ok(z,x) or not ok(z,y):
                            continue
                        for v,w in B[j]:
                            if y>v:
                                continue
                            V=(x,y,v,w)
                            if n:
                                if target%2 and any(u%2 and u<n for u in V):
                                    continue
                                if not target%2 and x<n:
                                    continue
                                V=tuple(sorted((n,)+V))
                            if all(ok(t,u) for t,u in combinations((z,)+V,2)):
                                yield b,z,V

def forced(signed,f):
    # Every possible principal part contains term 0 and has sum
    # divisible by f. Intersect all such subsets.
    A = [(signed[0],{0})]
    for i,x in enumerate(signed[1:],1):
        if x%f:
            A += [(u+x,I|{i}) for u,I in A]
    assert sum(signed)%f==0
    return set.intersection(*(I for u,I in A if u%f==0))

def block_test(name,p,k,b,z,C):
    signed=(1,-(1+k*b)*z)+tuple(residue(x,p)*x for x in C)
    X={q:forced(signed,q**e) for q,e in factors[name].items() if q!=p}
    D=data[name][2][0]
    V=(1,abs(z))+tuple(map(abs,C))
    for i,j in combinations(range(1,len(V)),2):
        x,y=V[i],V[j]
        if i!=1 and V.count(x)>1 and V.count(y)>1:
            continue
        modulus=p
        for q,A in X.items():
            if ((part(x,q)>=part(y,q) and i in A) or
                (part(y,q)>=part(x,q) and j in A)):
                modulus*=q
        d=gcd(x,y)
        a=d%modulus
        if min(a,modulus-a)>=min(d,D//lcm(x,y)):
            return None
    return X

def mixed_choices(p,k,q,b,z,C):
    v = (abs(z),)+tuple(map(abs,C))
    w = (-sign(z)*(1+k*b),)+tuple(residue(abs(x),p) for x in C)
    for t in product(*((0,residue(y,q)) if y%q else (0,) for y in v)):
        if k*t[0]**2+sum(u*u for u in t[1:])<=q-1 and dot(w,t)==-1:
            yield (0,)+t

def primary(name,p,q):
    k,r=local[name][p][:2]
    assert r==6
    T,Z,other=tables(name,p)
    L=list(coefficients(p,k,T,Z,other))
    assert len(L)==len(set(L))
    counts=Counter()
    left=[]
    for b,z,C in L:
        counts['degree']+=1
        if not overlaps(p,k,b,z,C,other):
            continue
        counts['overlaps']+=1
        X=block_test(name,p,k,b,z,C)
        if X is None:
            continue
        counts['block']+=1
        for t in mixed_choices(p,k,q,b,z,C):
            counts['mixed']+=1
            for x,(group,ell) in excluded.items():
                if group!=name:
                    continue
                if x==601425 and z==x and b==0:
                    i=1
                elif x!=601425 and C.count(x)==1:
                    i=C.index(x)+2
                else:
                    continue
                if not ell or (t[i] if ell==q else i in X[ell]):
                    counts[x]+=1
                    break
            else:
                left.append((b,z,C))
    print(name,counts)
    if name=='ON':
        assert not left
    else:
        assert left==[(0,-93555,(-248832,-168960,-5940,133056,197120))]

def last_suzuki():
    rows,cols,f,T=data["Suz"]
    X=(248832,168960,5940,133056,197120,93555)
    D=f[0]
    P=D//84
    pos=168960
    assert P%pos==0
    assert all((x%7==0 or abs(residue(x,7))>2) for x in X if x!=pos)
    # H on each nontrivial irreducible, obtained from the 7-singular classes.
    terms=[]
    for a,I in zip(T,rows):
        v=sum(Fraction(7*len(C)*b,h) for C,b,h in zip(cols,a,f)
              if C[0] in (18,34,41))/len(I)
        if v:
            terms.append((a[0]//len(I),int(v)))
            assert abs(v)==1
    assert sorted(terms)==[(10725,1),(14300,-1),(146432,-1),
                           (168960,1),(189540,1),(208494,-1)]

    @cache
    def compatible(x,y):
        return not y%7 or 2*gcd(x,y)>7*(11 if x%11 and y%11 else 1)

    for a in (1,-6):
        def terms7(v):
            return sorted(x for n in divisors("Suz",7) for x in (n,-n)
                          if x%7==v and not x%13 and (a*P*v)%x==0
                          and abs(residue(x,11))<=3
                          and (x>=10725*v or x<=-14300*v)
                          and all(compatible(x,z) for z in X))
        target=(1-a)*P-1-pos
        A=terms7(1)
        B=terms7(2)
        U=defaultdict(list)
        for x,y in pairs(A,2):
            if compatible(x,y):
                U[x+y].append((x,y))
        L=[]
        for e in A:
            if e%2==0:
                continue
            if (target-e)%2==0 and (target-e)//2 in B:
                y=(target-e)//2
                if compatible(e,y):
                    L.append((e,y))
            for i,xy in U.items():
                j=target-e-i
                if j<i or j not in U:
                    continue
                for x,y in xy:
                    for v,w in U[j]:
                        if y>v:
                            continue
                        if any(x0%2 and x0<e for x0 in (x,y,v,w)):
                            continue
                        V=tuple(sorted((e,x,y,v,w)))
                        if all(compatible(c,d) for c,d in combinations(V,2)):
                            L.append(V)
        assert len(L)==len(set(L))
        counts=Counter()
        for V in L:
            counts['degree']+=1
            if sum(residue(x,7)*residue(x,11) for x in V)!=-1:
                continue
            if sum(residue(x,11)**2 for x in V)>9:
                continue
            counts['overlap']+=1
            u=[1,pos]+[x*residue(x,7) for x in V]
            A2=forced(u,2**11)
            if 1 in A2:
                continue
            counts['remaining']+=1
            assert a==1 and len(V)==5 and V.count(-19305)==1
            i=2+V.index(-19305)
            assert i in A2 and i in forced(u,3**6)
        print("Suz at 7",a,len(A),len(B),counts)
        assert counts['remaining']==(4 if a==1 else 0)

if __name__=="__main__":
    for name in local:
        check_table(name)
    for x in excluded:
        verify(x)
    primary("ON",19,5)
    primary("Suz",13,7)
    last_suzuki()

