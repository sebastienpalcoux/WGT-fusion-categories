"""Integer verification for the third Conway group. Python 3.11 or newer.

The ordinary character data are from the GAP Character Table Library,
table Co3. The four lists are row orbits excluding the unit, column orbits
(both one-based), centralizer orders, and sums over each character orbit
evaluated on class representatives. No external software is needed.
Only the arithmetic is checked here. The local modular representation
arguments and the identification of the input table are separate.
"""
from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction
from itertools import product, combinations, combinations_with_replacement as pairs
from math import prod, gcd, lcm, isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


factors = {"Co3": {2:10,3:7,5:3,7:1,11:1,23:1}}
local = {"Co3": {23:(2,11,3520,275,9625,1)}}
D = 495766656000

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
data['Co3'] = (
    [(2,), (3,), (4,), (5,), (6, 7), (8,), (9,), (10, 11), (12,), (13,), (14,), (15,), (16, 17), (18, 19), (20,), (21,), (22,), (23,), (24,), (25,), (26,), (27,), (28,), (29,), (30,), (31,), (32,), (33,), (34,), (35,), (36,), (37,), (38,), (39,), (40,), (41,), (42,)] ,
    [(1,), (2,), (3,), (4,), (5,), (6,), (7,), (8,), (9,), (10,), (11,), (12,), (13,), (14,), (15,), (16,), (17,), (18,), (19,), (20,), (21,), (22,), (23,), (24, 25), (26,), (27,), (28,), (29,), (30,), (31,), (32,), (33, 34), (35,), (36, 37), (38, 39), (40,), (41,), (42,)] ,
    [495766656000, 2903040, 190080, 349920, 29160, 4536, 23040, 1536, 1500, 300, 4320, 1296, 216, 108, 72, 42, 192, 192, 32, 162, 81, 60, 20, 22, 144, 48, 36, 14, 30, 15, 18, 20, 21, 22, 23, 24, 24, 30] ,
    [
        [23, 7, -1, -4, 5, -1, -5, 3, -2, 3, 4, -2, 1, -1, -1, 2, 1, -3, 1, -1, 2, 2, -1, 1, -2, 0, 1, 0, 1, 0, 1, 0, -1, -1, 0, -2, 0, -1],
        [253, 13, -11, 10, 10, 1, 9, 1, 3, 3, 10, 4, -2, -2, 1, 1, -1, 3, -1, 1, 1, 3, -1, 0, 0, -2, 0, -1, 0, 0, 1, -1, 1, 0, 0, 2, 0, 0],
        [253, 29, -11, 10, 10, 1, -11, 5, 3, 3, 2, 2, 2, -2, 1, 1, -3, -3, 1, 1, 1, -1, -1, 0, -2, 2, -2, 1, 0, 0, -1, -1, 1, 0, 0, 0, 0, 2],
        [275, 35, 11, 5, 14, -1, 15, 7, 0, 5, 5, -1, 2, 2, -1, 2, 1, 5, 1, -1, 2, 0, 1, 0, 3, 1, 0, 0, 0, -1, -1, 0, -1, 0, -1, 1, -1, 0],
        [1792, 0, 32, 64, -8, -14, 0, 0, -8, 2, 0, 0, 0, -4, 2, 0, 0, 0, 0, 4, -2, 0, 2, -1, 0, 0, 0, 0, 4, 2, 0, 0, 0, -1, -2, 0, 0, 0],
        [1771, -21, 11, -11, 16, 7, -5, -5, -4, 1, 21, -3, 0, 2, -1, 0, -1, -1, -1, -2, -2, 4, 1, 0, 1, 1, -2, 0, -1, 1, 0, 0, 0, 0, 0, -1, -1, 1],
        [2024, 104, 0, -1, 26, 8, -24, 8, -1, 4, -1, 5, 2, 0, 0, 1, 4, -4, 0, -1, -1, -1, 0, 0, -3, -1, 0, -1, -1, 1, -1, 1, 1, 0, 0, 1, -1, -1],
        [7040, -128, 0, -88, 20, -16, 0, 0, -10, 0, -8, 16, 4, 0, 0, -2, 0, 0, 0, 2, 2, 2, 0, 0, 0, 0, 0, -2, 2, 0, -2, 0, -2, 0, 2, 0, 0, 2],
        [4025, 105, 1, -25, 29, -7, -35, 5, 0, 5, 15, -3, -3, 1, 1, 0, -1, -5, -1, 2, 2, 0, 1, -1, 1, -1, 1, 0, 0, -1, 0, 0, 0, 1, 0, -1, 1, 0],
        [5544, 168, 0, -45, 36, 0, 40, 8, -6, 4, 3, -3, 0, 0, 0, 0, -4, 4, 0, 0, 0, -2, 0, 0, 1, -1, -2, 0, 0, 1, 0, 0, 0, 0, 1, -1, 1, -2],
        [7084, -84, 44, 10, 19, -14, -4, -4, 9, -1, 18, 6, 3, -1, 2, 0, 0, 0, 0, 4, -2, 1, -1, 0, 2, 2, -1, 0, 0, -1, 0, 1, 0, 0, 0, 0, 0, -2],
        [8855, 231, 55, -1, 35, -7, 19, 11, 5, 0, -9, -3, 3, 1, 1, 0, 5, 1, 1, 2, -4, 1, 0, 0, 1, -1, 1, 0, -1, 0, 0, -1, 0, 0, 0, -1, 1, 1],
        [19250, 210, -110, 80, -10, 14, 10, -6, 0, 0, 0, 12, 6, -2, -2, 0, 6, -2, -2, -4, 2, 0, 0, 0, 4, 0, -2, 0, 0, 0, 0, 0, 0, 0, -1, 0, 4, 0],
        [41216, 0, -32, -256, -40, 14, 0, 0, 16, 6, 0, 0, 0, 4, -2, 0, 0, 0, 0, -4, -4, 0, -2, -1, 0, 0, 0, 0, 4, 0, 0, 0, 0, 1, 0, 0, 0, 0],
        [23000, 280, 120, 50, 5, 8, 40, 8, 0, 0, 10, 10, 1, 3, 0, -2, 0, 0, 0, -1, 2, 0, 0, -1, -2, 2, 1, 0, 0, 0, 1, 0, 1, -1, 0, 0, 0, 0],
        [26082, -126, -54, 81, 0, 0, -6, 10, 7, -3, 9, 9, 0, 0, 0, 0, 2, 2, -2, 0, 0, -1, 1, 1, -3, 1, 0, 0, 1, 0, 0, -1, 0, 1, 0, -1, -1, -1],
        [31625, 265, -55, 35, 35, -1, -55, 9, 0, 0, -5, -5, -5, -1, -1, -1, 1, 1, 1, -1, -1, 0, 0, 0, -1, 3, -1, -1, 0, 0, 1, 0, -1, 0, 0, 1, 1, 0],
        [31625, -55, -55, 35, 35, -1, 25, -7, 0, 0, 35, -1, -1, -1, -1, -1, 1, 1, 1, -1, -1, 0, 0, 0, -5, -1, 1, 1, 0, 0, -1, 0, -1, 0, 0, 1, 1, 0],
        [31625, 505, -55, 35, 35, -1, -35, 5, 0, 0, -5, 1, 7, -1, -1, -1, -5, -1, -1, -1, -1, 0, 0, 0, 1, -1, 1, 1, 0, 0, 1, 0, -1, 0, 0, 1, -1, 0],
        [31878, 294, -66, 45, 45, 0, 46, -2, 3, 3, -3, -3, -3, -3, 0, 0, 2, 2, -2, 0, 0, -1, -1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, -1, -1, 2],
        [40250, -70, 10, -115, -25, 14, 10, 10, 0, 0, 5, -7, -1, 1, -2, 0, -2, -2, -2, 5, -1, 0, 0, 1, 1, 1, 1, 0, 0, 0, -1, 0, 0, -1, 0, 1, 1, 0],
        [57960, 168, 120, 126, 45, 0, -40, -8, 10, 0, 6, 6, -3, 3, 0, 0, 0, 0, 0, 0, 0, -2, 0, 1, 2, -2, -1, 0, 1, 0, 0, 0, 0, -1, 0, 0, 0, 1],
        [63250, 210, -110, -65, -20, 22, -30, 2, 0, 0, 15, 3, 0, -2, -2, -2, 2, 2, 2, 4, 1, 0, 0, 0, 3, -1, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, -1, 0],
        [73600, 0, 144, 160, 16, 13, 0, 0, 0, -5, 0, 0, 0, 0, -3, 2, 0, 0, 0, 4, 1, 0, -1, -1, 0, 0, 0, 0, 0, 1, 0, 0, -1, 1, 0, 0, 0, 0],
        [80960, -448, 0, 176, 50, 8, 0, 0, 10, 0, -16, -16, 2, 0, 0, -2, 0, 0, 0, -1, 2, 2, 0, 0, 0, 0, 0, 0, 1, 0, -1, 0, 1, 0, 0, 0, 0, -1],
        [91125, 405, 45, 0, 0, 27, 45, -3, 0, 0, 0, 0, 0, 0, 3, -1, -3, -3, 1, 0, 0, 0, 0, 1, 0, 0, 0, -1, 0, 0, 0, 0, -1, 1, -1, 0, 0, 0],
        [93312, 0, -144, 0, 0, 27, 0, 0, 12, -3, 0, 0, 0, 0, 3, 2, 0, 0, 0, 0, 0, 0, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, 1, 0, 0, 0],
        [129536, -512, 0, -64, 44, 8, 0, 0, -14, -4, 16, -8, 4, 0, 0, 1, 0, 0, 0, -1, -1, -2, 0, 0, 0, 0, 0, -1, 1, -1, 1, 0, 1, 0, 0, 0, 0, 1],
        [129536, 512, 0, -64, 44, 8, 0, 0, -14, -4, -16, 8, -4, 0, 0, 1, 0, 0, 0, -1, -1, 2, 0, 0, 0, 0, 0, 1, 1, -1, -1, 0, 1, 0, 0, 0, 0, -1],
        [177100, 140, 44, -20, -29, -14, -20, 12, 0, -5, 20, -4, -1, -1, 2, 0, 0, 0, 0, -5, 1, 0, -1, 0, 4, 0, 1, 0, 0, 1, -1, 0, 0, 0, 0, 0, 0, 0],
        [184437, 405, -99, 0, 0, -27, 45, -3, 12, -3, 0, 0, 0, 0, -3, 1, -3, -3, 1, 0, 0, 0, 1, 0, 0, 0, 0, -1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
        [221375, 735, 55, -160, -25, -7, -25, -9, 0, 0, 0, -12, 3, 1, 1, 0, 3, 3, -1, 2, 2, 0, 0, 0, -4, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [226688, 0, -176, 320, -40, -7, 0, 0, -12, 3, 0, 0, 0, 4, 1, 0, 0, 0, 0, 2, -1, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [246400, 0, 176, 160, -56, 7, 0, 0, 0, 5, 0, 0, 0, -4, -1, 0, 0, 0, 0, -2, -2, 0, 1, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 1, 0, 0, 0],
        [249480, -504, 0, -81, 0, 0, -24, 8, 5, 0, -9, 9, 0, 0, 0, 0, -4, 4, 0, 0, 0, 1, 0, 0, -3, -1, 0, 0, -1, 0, 0, 1, 0, 0, -1, -1, 1, 1],
        [253000, -440, 0, -125, 10, -8, 40, 8, 0, 0, -5, 1, -2, 0, 0, -1, 4, -4, 0, 1, 1, 0, 0, 0, 1, -1, -2, 1, 0, 0, 1, 0, -1, 0, 0, 1, -1, 0],
        [255024, -336, 0, -126, 36, 0, -16, -16, -1, 4, -6, 6, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 2, 2, 2, 0, -1, 1, 0, -1, 0, 0, 0, 0, 0, -1],
    ])

proofs = {
    -7776 : [
        (-1, 1, {32: 5544, 37: 23, 38: 253, 39: 253, 40: 5819, 41: 12880, 42: 1771, 43: 2024, 45: 4025, 47: 7084, 48: 1, 92: 4048}) ,
    ],
    -11340 : [
        (-1, 1, {32: 5544, 37: 253, 38: 23, 39: 253, 41: 5819, 42: 12880, 43: 1771, 44: 2024, 46: 4025, 48: 7084, 49: 8855, 50: 1, 95: 3542}) ,
    ],
    -14904 : [
        (5, 36, {32: 945, 33: 483, 36: 8694, 37: 1518, 39: 552, 43: 11109, 44: 11661, 46: 1449, 47: 10626, 49: 11109, 50: 2, 95: 966, 100: 1012}) ,
        (-1, 1, {5: 253, 32: 5544, 38: 276, 41: 6072, 42: 16422, 46: 5796, 48: 10626, 49: 10626, 50: 1}) ,
    ],
    27945 : [
        (1, 729, {33: 5152, 37: 35696, 39: 14720, 44: 89424, 46: 95312, 47: 149408, 49: 203504, 50: 231840, 51: 103040, 52: 316848, 53: 51520, 54: 5, 85: 15088, 86: 4480, 102: 20608, 108: 667}) ,
        (3, -32, {31: 621, 37: 1242, 39: 1242, 44: 1242, 48: 8694, 49: 8694, 50: 30429, 52: 21735, 53: 47817, 54: 1, 86: 1701, 90: 8694, 108: 161}) ,
        (-1, 1, {1: 34569, 3: 167440, 32: 7237440, 33: 1646064, 37: 443808, 40: 2295216, 42: 5007744, 43: 5448240, 44: 1576512, 46: 5007744, 48: 6166944, 51: 35796096, 52: 1715616, 53: 10618272, 54: 697, 69: 501216, 85: 4738368}) ,
    ],
    40250 : [
        (2, 210, {22: 506, 26: 5060, 32: 5500, 36: 46690, 41: 12144, 42: 80454, 43: 11132, 44: 11132, 46: 12144, 47: 11132, 48: 47058, 49: 58190, 51: 184690, 53: 58190, 54: 58190, 55: 58190, 56: 58190, 57: 126500, 58: 3, 95: 10120, 116: 575}) ,
        (-1, 1, {2: 161, 32: 1496, 36: 34776, 38: 184, 39: 2024, 40: 4048, 42: 34408, 44: 2024, 46: 3864, 47: 4048, 50: 38456, 51: 38456, 53: 38456, 54: 40480, 55: 40480, 56: 42504, 57: 38640, 58: 1, 95: 2024}) ,
    ],
    558900 : [
        (76, 540, {24: 1881768, 27: 5028352, 29: 29624, 30: 59248, 31: 3462696, 33: 29624, 36: 27601840, 42: 3670800, 43: 7527072, 48: 7230832, 50: 236992, 51: 16460640, 52: 20252512, 55: 37398368, 57: 7467824, 58: 40982872, 59: 42537488, 60: 41219864, 61: 75290040, 62: 94990000, 63: 21204344, 64: 128167592, 65: 150173072, 66: 90430480, 67: 157492776, 68: 147459256, 69: 161077280, 70: 213856944, 71: 239132656, 72: 273213136, 73: 273094640, 74: 265745312, 75: 949, 90: 1625456, 97: 1269968, 107: 4029088, 112: 8475408, 150: 66677}) ,
        (2, 540, {29: 985600, 30: 13749120, 31: 778800, 37: 5536080, 41: 4634784, 43: 572880, 46: 46381104, 47: 69244560, 48: 39454800, 49: 176872080, 51: 36738240, 52: 218378160, 54: 67230240, 56: 80683680, 57: 5248320, 58: 96188400, 59: 319814880, 61: 351253056, 62: 60448080, 63: 395139360, 65: 136641120, 66: 361228560, 67: 447441456, 68: 315656880, 69: 678326880, 70: 202060320, 71: 729623664, 72: 384420960, 73: 384698160, 74: 446680080, 75: 1977, 76: 222805, 103: 3610992, 109: 17241840, 111: 55510560, 130: 7632240, 139: 71610000, 150: 1398306}) ,
        (3, 1215, {2: 234216360, 20: 926374680, 25: 1457462160, 28: 2266525800, 32: 177629760, 35: 242910360, 36: 38768284800, 37: 5874113520, 39: 6290531280, 42: 47006023680, 44: 460682640, 50: 57506636880, 52: 37148070960, 54: 53134250400, 55: 35184021840, 56: 51216105600, 57: 47304401760, 59: 32775684480, 60: 57506636880, 61: 32775684480, 62: 65505464640, 63: 22114406160, 64: 127384488000, 65: 54203165280, 66: 81434263680, 67: 90282321360, 68: 143624780640, 69: 112144253760, 70: 228448586520, 71: 134390634840, 72: 118639715040, 73: 118179032400, 74: 112809866400, 75: 590135, 76: 28628721, 96: 825895224, 102: 1623865320, 150: 164136280}) ,
        (4, 1215, {2: 31611384, 3: 165652256, 32: 12741442560, 37: 2195538048, 38: 3752678160, 39: 4820937264, 40: 3429052704, 41: 20966798160, 43: 9598593312, 44: 20045104992, 46: 26268747120, 47: 24278794848, 48: 5150464704, 49: 31625781264, 50: 13977865440, 51: 34373154816, 52: 1597470336, 54: 39978072288, 55: 21709464480, 56: 49837336560, 57: 43407124992, 58: 13977865440, 59: 25724780928, 60: 33257679840, 63: 71707138272, 64: 10135673856, 65: 48097234944, 66: 97335520128, 67: 47235545280, 68: 79647274080, 69: 115610029920, 72: 76830060384, 73: 81063750240, 74: 101108855232, 75: 304577, 76: 50228343, 111: 10095611904, 150: 539970816}) ,
        (-1, 1, {3: 24610943, 4: 24342234, 20: 54728730, 22: 91547820, 25: 17605350, 26: 435103650, 28: 469476, 32: 669615660, 35: 3521070, 41: 35210700, 47: 35210700, 50: 281685600, 51: 10793253240, 54: 267601320, 55: 105632100, 56: 246474900, 57: 190137780, 58: 6301541610, 60: 6548016510, 61: 904914990, 63: 7026882030, 64: 5607890820, 65: 10058523300, 66: 10283871780, 67: 13754473110, 68: 13465745370, 69: 20267278920, 70: 9247503510, 71: 14168785680, 72: 20091225420, 73: 20126436120, 74: 20063056860, 75: 70595, 76: 251505, 99: 1760535, 102: 51877098, 111: 218306340, 112: 830972520}) ,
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



# Signed degree and additional principal primes required.
excluded = {
    -7776:(), -10350:(5,), -11340:(), -14904:(7,),
    27945:(7,), 40250:(), 558900:(3,5,7),
}

def bounds(x):
    used = excluded[x]
    n = abs(x)
    rows,cols,F,table = data["Co3"]
    special = x==27945
    def char(d):
        return next(r for r,o in zip(table,rows) if r[0]==d*len(o))
    # For the special row remove one 896. Off 11 and 22 the two
    # characters agree. The 20608 characters may occur singly here.
    off = [0]*len(cols)
    T = [r[:] for r in table]
    if special:
        for d in [896,20608]:
            r = char(d)
            assert all(a%2==0 or f==22 for a,f in zip(r,F))
            h = [a//2 if f!=22 else 0 for a,f in zip(r,F)]
            if d==896:
                off = h
            else:
                assert sum(r[j] for j,f in enumerate(F) if f==22)==0
                T[T.index(r)] = h
    left = n-off[0]
    T = [r for r in T if r[0]<=left]
    A,L,H,M = [],[],[],[]
    def add(row,l,h,m=1):
        assert all(int(a)==a for a in row+[l,h,m])
        A.append(list(map(int,row)))
        L.append(int(l))
        H.append(int(h))
        M.append(int(m))
    for j,f in enumerate(F):
        if f==22:
            continue
        row = [r[j] for r in T]
        if j==0:
            add(row,left,left)
        elif f==23:
            t=residue(n,23)-off[j]
            add(row,t,t)
        else:
            u=D//f
            m=n//gcd(n,u)
            m*=prod(q for q in used if (u//gcd(n,u))%q)
            lim=isqrt((f*f-1)//(1+special))
            add(row,-lim+(n+lim)%m-off[j],lim-(lim-n)%m-off[j],m)
    for p in (11,7):
        if p==7 and p not in used and n%7:
            continue
        def value(r):
            freq = [22] if p==11 else [42,14,21]
            return sum(Fraction(p*r[j],f) for j,f in enumerate(F) if f in freq)
        t=residue(n,7) if p==7 else 0 if special else sign(x)
        add([value(r) for r in T],t,t)
    for i,r in enumerate(T):
        add(unit(len(T),i),0,left//r[0])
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



def data23():
    # For constant labels store the signed value, for a special
    # pair the sum of the two coordinates of a signed column.
    C,Z = {},{}
    for d in divisors("Co3",23):
        v = residue(d,23)
        if abs(v)<=3 and d>=abs(v)*(3520 if v>0 else 275):
            C[d]=v
        for b in (0,1):
            for s in (-1,1):
                if (d-11*s*(1+2*b))%23:
                    continue
                # If the special sign is opposite, subtract the
                # complementary ordinary exceptional constituent.
                w=-s*(b+int(s<0))
                if d>=9625+abs(w)*(3520 if w>0 else 275):
                    Z[d]=-s*(1+2*b)
    assert C.keys().isdisjoint(Z)
    return C,Z

def checks23(z,T,C,Z):
    balance=1
    norm=0
    if z%23:
        assert abs(z) in C
        h=C[abs(z)]
        balance-=sign(z)*h
        norm+=2*h*h
    seen=False
    for x,c in Counter(T).items():
        if x%23==0:
            continue
        d=abs(x)
        if d in C:
            balance+=sign(x)*c*C[d]
            norm+=c*C[d]**2
        elif d in Z:
            if seen or c!=2:
                return False
            seen=True
            h=Z[d]
            b=(abs(h)-1)//2
            balance+=sign(x)*h
            norm+=2*b+2*b*b
        else:
            return False
    return not balance and norm<=10

@cache
def compatible(x,y):
    return 2*gcd(x,y)>11*(23 if x%23 and y%23 else 1)

def eleven():
    C,Z=data23()
    def terms(special):
        for d in divisors("Co3",11):
            if (D//22)%d:
                continue
            if d%23:
                if special and (d not in C or 2*C[d]**2>10):
                    continue
                if not special and d not in C and d not in Z:
                    continue
            for x in (-d,d):
                if special:
                    if x%11==5 and (x>=896 or x<=-896-26082):
                        yield x
                else:
                    if x%11==1 and (x>=26082 or x<=-1792):
                        yield x
    T=sorted(terms(False))
    R=sorted(terms(True))
    print("Individual choices",len(T),len(R))
    A=defaultdict(list)
    for x,y in pairs(T,2):
        if compatible(x,y):
            A[x+y].append((x,y))
    for z in R:
        for i,U in A.items():
            j=z-1-i
            if i>j or j not in A:
                continue
            for x,y in U:
                if not compatible(x,z) or not compatible(y,z):
                    continue
                for a,b in A[j]:
                    if y<=a and all(compatible(c,d) for c in (x,y,z) for d in (a,b)):
                        yield z,(x,y,a,b),C,Z

def forced(L,m):
    assert sum(L)==0
    R=[(1,{0})]
    for i,x in enumerate(L[1:],1):
        if x%m:
            R.extend([(s+x,A|{i}) for s,A in R])
    return set.intersection(*(A for s,A in R if s%m==0))

def blocks(z,T):
    L=(1,-z)+T
    d=list(map(abs,L))
    B={q:forced(L,part(D//22,q)) for q in factors["Co3"] if q!=11}
    for i,j in combinations(range(1,6),2):
        if i!=1 and d.count(d[i])>1 and d.count(d[j])>1:
            continue
        x,y=d[i],d[j]
        P=11*prod(q for q,R in B.items()
                  if i in R and part(x,q)>=part(y,q)
                  or j in R and part(y,q)>=part(x,q))
        g=gcd(x,y)
        if min(g%P,(-g)%P)>=min(g,D//lcm(x,y)):
            return None
    return B

def seven(d,s):
    for t in product(*[(0,residue(n,7)) if n%7 else (0,) for n in d]):
        if 2*t[0]**2+sum(h*h for h in t[1:])<=6 and dot(s,t)==-1:
            yield t

def projection(d,s,t):
    # Test the block of a known label of 3-part 729 in U_7.
    for n,h in zip(d,t):
        if not h or n%729:
            continue
        assert part(n,3)==729
        I=[i for i,x in enumerate(d)
           if part(x,3)==729 and x%7 and (not t[i] or (t[i]*n-h*x)%2187==0)]
        # Omit degrees divisible by 7. Each contributes zero.
        # The two columns are considered separately, so each column
        # has just one occurrence of the special degree.
        if all(t[i] for i in I):
            if not any(sum(s[i]*t[i]*a for i,a in zip(I,u))==0
                       for u in product([0,1],repeat=len(I)) if any(u)):
                return False
    return True

def main():
    check_table("Co3")
    for x in excluded:
        verify(x)
    counts=Counter()
    rejects=Counter()
    final=[]
    for z,T,C,Z in eleven():
        counts['degree']+=1
        if not checks23(z,T,C,Z):
            continue
        counts['23']+=1
        B=blocks(z,T)
        if not B:
            continue
        counts['blocks']+=1
        d=list(map(abs,(z,)+T))
        s=list(map(sign,(-z,)+T))
        for t in seven(d,s):
            counts['7']+=1
            if any((D//42)*h%n for n,h in zip(d,t)):
                continue
            counts['div']+=1
            if not projection(d,s,t):
                continue
            counts['projection']+=1
            for i,x in enumerate((z,)+T):
                if x not in excluded or ((i==0)!=(x==27945)):
                    continue
                if i!=0 and d.count(d[i])!=1:
                    continue
                if all((t[i]!=0 if q==7 else i+1 in B[q]) for q in excluded[x]):
                    rejects[x]+=1
                    break
            else:
                final.append((z,T,t))
    print("Degree calculations",counts)
    print("Exclusions by character inequalities",rejects)
    print("Remaining",final)
    assert final==[(-368000,(-670680,26082,91125,185472),(0,0,0,-1,0))]

if __name__=="__main__":
    main()

