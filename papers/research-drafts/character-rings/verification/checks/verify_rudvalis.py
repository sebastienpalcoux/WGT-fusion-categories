"""Character inequalities and signed degree identities for the Rudvalis group.

Run with Python 3.11 or later, with assertions enabled. No optimizer or external
data are needed. This checks the integer calculations, not the categorical
lemmas or the identification of the ordinary character table.
"""
from functools import cache
from itertools import product, combinations_with_replacement as tuples
from collections import defaultdict, Counter
from math import gcd

if not __debug__:
    raise RuntimeError("Run without -O to keep the assertions enabled.")

D = 2**14 * 3**3 * 5**3 * 7 * 13 * 29
assert D == 145926144000

def residue(n,p):
    return (n+p//2)%p - p//2

def divisors(p):
    # Prime-to-p divisors with at least two different prime factors.
    primes = [a for a in [2,3,5,7,13,29] if a != p]
    exps = [14,3,3,1,1]
    ans = []
    for powers in product(*(range(e+1) for e in exps)):
        if sum(e>0 for e in powers) < 2:
            continue
        n = 1
        for a,e in zip(primes,powers):
            n *= a**e
        ans.append(n)
    return sorted(ans)

def at29():
    T = [s*n for n in divisors(29) if n >= 378 for s in [1,-1]]
    odd = [x for x in T if x%2 and gcd(x,110592)>14 and x%29 in (1,3)]
    assert odd == [61425]
    target = -110592 - 1 - 3*61425
    assert target == -294868 and target//2 not in T
    singles = [x for x in T if x%29 == 1]
    pairs = {x+y for x,y in tuples(singles,2)}
    assert not pairs.intersection(target-y for y in pairs)
    print("At 29, terms and distinct pair sums",len(singles),len(pairs))

# The assertions below that exclude a unique occurrence use orbit sums
# in the ordinary character table. Their data and proofs follow the
# signed degree calculation.
excluded = {-232000,-108576,-84825,-43875,-29000,-20880,-18850,-8700,
            -5655,-4640,-3625,-3016,-2610,27000,47125,60320,97875,179712}
assert all(x%7 == 1 for x in excluded)

def at7_terms(a):
    T = []
    for n in divisors(7):
        if D//28 * a % n or n == 110592:
            continue
        e = abs(residue(n,29))
        if e > 3 and (e < 12 or n < 110592):
            continue
        for x in [n,-n]:
            if x%7 == a and (x >= 21750*a or x <= -783*a):
                T.append(x)
    return sorted(T)

@cache
def compatible(x,y):
    return 2*gcd(x,y) > (203 if x%29 and y%29 else 7)

def at7():
    T,U = at7_terms(1), at7_terms(2)
    assert excluded <= set(T)
    odds = [x for x in T if x%2]
    print("At 7, single, double and odd single terms",len(T),len(U),len(odds))
    counts = Counter()

    def test(A,B=()):
        # One occurrence of t = +/-2 contributes 2x, at cost four.
        all_terms = A+B
        if any(not compatible(x,y) for x,y in tuples(all_terms,2)):
            return
        counts["2+2" if B else "six"] += 1
        if any(A.count(x)==1 for x in excluded):
            return
        counts["character"] += 1
        Y = [x for x in all_terms if x%29]
        if sum(residue(x,29)**2 for x in Y if abs(residue(x,29))<=3)>13:
            return
        special = [x for x in Y if abs(residue(x,29))>3]
        if special and (len(special)!=2 or special[0]!=special[1]):
            return
        counts["29"] += 1
        # The signed overlap with the block at 13.
        possible = {0}
        for x in all_terms:
            r = residue(x,13)
            if not r or abs(r)>3 or x == -783:
                continue
            v = r * (2 if x in B else 1)
            extra = {z+v for z in possible}
            if x == 21750 and A.count(x)<=2:
                possible = extra
            else:
                possible.update(extra)
        if -1 in possible:
            counts["13"] += 1
            print("Unexpected",A,B)
    # Extract the coefficient for each possible odd single term
    # by splitting the other five terms into three and two.
    pairs = defaultdict(list)
    for x,y in tuples(T,2):
        if compatible(x,y):
            pairs[x+y].append((x,y))
    for x in odds:
        for y in U:
            z = -1-x-2*y
            if z in T:
                test((x,z),(y,))
    # A sum can be counted once for each distinct odd term.
    for x in odds:
        allowed = [y for y in T if compatible(x,y)]
        for i,j,k in tuples(allowed,3):
            for u,v in pairs.get(-1-x-i-j-k,()):
                if k<=u:
                    test((x,i,j,k,u,v))
    print("Coefficient counts",counts)
    assert counts["13"] == 0

# Ordinary data. Rows are sums over nontrivial Galois orbits.
# The original rows and the representative columns are in GAP order,
# counting from one. Row multiplicities are the orbit lengths.

row_indices = [(2, 3), (4,), (5,), (6,), (7,), (8,), (9,), (10,), (11, 12, 13), (14,), (15, 16), (17, 18, 19), (20,), (21,), (22,), (23,), (24,), (25,), (26,), (27,), (28,), (29,), (30, 31), (32,), (33,), (34, 35), (36,)]
col = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 24, 25, 27, 28, 30, 32, 35]
centralizers = [145926144000, 245760, 116480, 2160, 7680, 3840, 1024, 512, 1000, 300, 48, 28, 96, 64, 32, 40, 20, 24, 12, 52, 28, 15, 16, 20, 20, 24, 52, 29]
table = [
    [756, -12, 28, 0, 12, -12, 4, -4, 6, 6, 0, 0, 0, -4, 0, -2, -2, 0, 0, 2, 0, 0, 0, 2, -2, 0, 2, 2],
    [406, 22, -14, 1, 10, -10, -2, 2, 6, 1, 1, 0, -4, -2, 0, 2, 1, 1, -1, 3, 0, 1, 0, 0, 0, -1, -1, 0],
    [783, 15, -1, 0, 15, 15, -1, -1, 8, 3, 0, -1, 3, 3, -1, 0, -1, 0, 0, 3, -1, 0, 1, 0, 0, 0, -1, 0],
    [3276, 76, 0, 9, 16, 4, 4, 8, 1, -4, 1, 0, 2, 0, 2, 1, 0, 1, 1, 0, 0, -1, 0, 1, -1, -1, 0, -1],
    [3654, 70, 14, 9, -2, -10, 6, -2, 4, -1, 1, 0, -2, 2, 2, 0, -1, 1, -1, 1, 0, -1, 0, -2, 0, 1, 1, 0],
    [20475, -5, 91, 9, -5, -5, -5, -5, 0, 5, 1, 0, -1, 3, -1, 0, 1, 1, 1, 0, 0, -1, -1, 0, 0, -1, 0, 1],
    [21750, -10, -90, 15, -10, -10, 6, 6, 0, 0, -1, 1, 2, 2, -2, 0, 0, -1, -1, 1, 1, 0, 0, 0, 0, -1, 1, 0],
    [23751, 71, 91, -9, 11, -1, -1, 3, 1, 1, -1, 0, 1, 3, 1, 1, 1, -1, -1, 0, 0, 1, -1, 1, -1, 1, 0, 0],
    [81000, 360, -120, 0, 0, 0, 24, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, -3, -1, 0, 0, 0, 0, 0, -3, 3],
    [27405, 141, 105, 0, 9, 21, 5, 1, 5, 0, 0, 0, 3, -3, -1, 1, 0, 0, 0, 1, 0, 0, -1, -1, 1, 0, 1, 0],
    [69888, 256, 0, 12, 0, 0, 0, 0, -12, 8, 4, 0, 0, 0, 0, -4, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, -2],
    [131544, 216, -168, 0, 0, 0, -24, 0, -6, 9, 0, 0, 0, 0, 0, 6, -3, 0, 0, -3, 0, 0, 0, 0, 0, 0, 1, 0],
    [45500, 60, 0, 5, 40, -20, 4, 0, 0, 0, -3, 0, -2, 0, -2, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, -1],
    [52780, -84, 0, -5, -16, 4, 4, 8, 5, 0, 3, 0, -2, 0, -2, 1, 0, -1, 1, 0, 0, 0, 0, -1, -1, 1, 0, 0],
    [63336, 104, 0, -6, 16, -24, -8, 0, 11, -4, 2, 0, 0, 0, 0, -1, 0, -2, 0, 0, 0, -1, 0, 1, 1, 0, 0, 0],
    [65975, 55, 91, 14, -5, 15, -1, 3, 0, 5, -2, 0, -3, -1, 1, 0, 1, -2, 0, 0, 0, -1, 1, 0, 0, 0, 0, 0],
    [71253, -171, -91, 0, 21, 21, 5, 5, 3, 3, 0, 0, -3, 1, 1, -1, -1, 0, 0, 0, 0, 0, -1, 1, 1, 0, 0, 0],
    [75400, -120, 104, 16, 0, 0, -8, 0, 0, -5, 0, 3, 0, 0, 0, 0, -1, 0, 0, 0, -1, 1, 0, 0, 0, 0, 0, 0],
    [76125, -35, 105, -15, 25, 5, 5, 1, 0, 0, 1, 0, -1, 1, -1, 0, 0, 1, -1, -3, 0, 0, 1, 0, 0, -1, 1, 0],
    [81432, 24, -104, 0, 24, 24, -8, -8, 7, -3, 0, 1, 0, 0, 0, -1, 1, 0, 0, 0, 1, 0, 0, -1, -1, 0, 0, 0],
    [91350, -170, -14, 9, 10, -10, -2, 2, 0, 5, 1, 0, 4, -2, 0, 0, 1, 1, -1, -1, 0, -1, 0, 0, 0, 1, -1, 0],
    [95004, -100, 0, -9, 8, -20, 4, 0, 4, 4, -1, 0, 2, 0, 2, 0, 0, -1, 1, 0, 0, 1, 0, -2, 0, -1, 0, 0],
    [196560, -48, 0, 0, -48, 0, 16, -16, 10, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, -2],
    [102400, 0, 64, 16, 0, 0, 0, 0, 0, -5, 0, -3, 0, 0, 0, 0, -1, 0, 0, -1, 1, 1, 0, 0, 0, 0, -1, 1],
    [105560, 88, 0, -10, -40, 0, -8, 8, 10, 0, -2, 0, 0, 0, 0, -2, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [221184, 0, -128, 0, 0, 0, 0, 0, -16, -6, 0, -2, 0, 0, 0, 0, 2, 0, 0, 2, -2, 0, 0, 0, 0, 0, 2, 1],
    [118784, 0, 64, -16, 0, 0, 0, 0, -16, -1, 0, 1, 0, 0, 0, 0, -1, 0, 0, 3, 1, -1, 0, 0, 0, 0, -1, 0],
]

# Each step contains a target row and lower bound, then the multipliers.
proofs = {
-108576: [
    (8, 26, {26: 197925, 27: 163800, 29: 1055600, 31: 263900, 32: 263900, 34: 1319500, 35: 263900, 37: 527800, 39: 527800, 40: 791700, 41: 1319500, 42: 527800, 43: 791700, 44: 263900, 46: 2375100, 47: 791700, 48: 1055600, 49: 1055600, 50: 1583400, 51: 8, 62: 216775, 70: 137025, 71: 989625, 102: 73892}),
    (-1, 1, {8: 42224, 20: 79170, 27: 29120, 29: 52780, 33: 52780, 34: 211120, 35: 52780, 37: 52780, 38: 844480, 39: 211120, 42: 263900, 43: 158340, 44: 527800, 47: 211120, 48: 211120, 51: 4, 62: 49010, 70: 114695, 77: 39585, 92: 211120}),
],
-20880: [
    (-1, 1, {0: 1, 29: 1914, 31: 17226, 32: 17226, 37: 2320, 56: 783, 61: 378}),
],
-232000: [
    (2, 860, {28: 422240, 29: 179452, 32: 211120, 33: 559468, 35: 559468, 37: 770588, 38: 253344, 40: 168896, 41: 211120, 42: 253344, 43: 728364, 45: 1456728, 46: 591136, 47: 42224, 48: 168896, 49: 380016, 50: 760032, 52: 422240, 54: 1298388, 55: 4, 66: 217906, 74: 93583, 75: 29406, 81: 31465, 82: 13104, 94: 580580, 99: 179452, 110: 5104}),
    (-1, 1, {2: 261, 26: 12180, 29: 52780, 34: 95004, 36: 73892, 38: 63336, 39: 126672, 40: 42224, 41: 52780, 42: 63336, 43: 42224, 44: 95004, 47: 158340, 48: 95004, 49: 95004, 50: 190008, 51: 137228, 52: 105560, 53: 158340, 54: 200564, 55: 1, 66: 377, 74: 12180, 75: 49387, 82: 3276}),
],
-84825: [
    (2, 377, {26: 50547, 29: 147784, 33: 95004, 34: 95004, 35: 95004, 37: 95004, 38: 63336, 39: 42224, 40: 52780, 41: 63336, 42: 137228, 44: 116116, 46: 158340, 47: 1, 58: 29406, 66: 35931, 67: 128934, 74: 3276, 94: 783}),
    (-1, 1, {2: 261, 26: 12180, 29: 52780, 34: 95004, 36: 73892, 38: 63336, 39: 42224, 40: 52780, 41: 63336, 42: 42224, 43: 95004, 46: 158340, 47: 1, 58: 377, 66: 12180, 67: 49387, 74: 3276}),
],
179712: [
    (54, 0, {20: 5320224, 27: 1572480, 30: 3377920, 38: 2026752, 39: 3715712, 40: 3377920, 41: 5742464, 42: 2026752, 43: 3377920, 44: 9120384, 45: 19929728, 46: 5742464, 47: 2026752, 48: 9120384, 49: 9120384, 51: 5404672, 52: 5742464, 53: 71, 64: 2135328, 72: 474208, 79: 928928, 103: 7431424, 106: 23751}),
    (55, 104, {19: 519680, 20: 3402048, 28: 3637760, 30: 2026752, 32: 1818880, 34: 1818880, 36: 41158656, 37: 1818880, 38: 8107008, 39: 26347776, 40: 2026752, 42: 8107008, 43: 2026752, 44: 2026752, 47: 8107008, 48: 207872, 49: 2026752, 50: 2234624, 51: 10133760, 53: 63, 54: 39585, 64: 506688, 80: 3214848, 106: 47328}),
    (57, -48, {20: 24321024, 27: 15375360, 30: 16889600, 31: 5404672, 32: 35805952, 33: 3377920, 34: 24996608, 35: 8782592, 37: 44588544, 38: 102688768, 39: 96608512, 41: 44588544, 42: 31076864, 43: 54046720, 45: 60802560, 46: 2702336, 48: 3377920, 49: 39183872, 51: 127009792, 52: 61478144, 53: 633, 54: 108199, 64: 579072, 72: 8353856, 79: 15031744, 106: 1266720}),
    (8, 12, {11: 1856000, 26: 4872000, 28: 23385600, 29: 40275200, 30: 44172800, 31: 10393600, 32: 22086400, 33: 11692800, 35: 22086400, 36: 41574400, 37: 44172800, 40: 14291200, 41: 18188800, 42: 59763200, 43: 25984000, 47: 37676800, 49: 22086400, 50: 37676800, 51: 63660800, 53: 209, 54: 106575, 55: 69600, 72: 4872000, 73: 4640000, 80: 1612800, 106: 3222016}),
    (65, 0, {8: 10471552, 20: 39585000, 27: 27664000, 29: 146728400, 32: 92892800, 33: 20056400, 35: 20056400, 37: 20056400, 38: 354681600, 39: 193174800, 40: 152006400, 41: 33779200, 43: 172062800, 44: 72836400, 45: 99226400, 51: 59113600, 52: 389516400, 53: 1277, 54: 329875, 64: 980200, 72: 42366100, 79: 18209100, 101: 92892800, 106: 23223200}),
    (67, 0, {8: 1737216, 11: 88670400, 20: 316680000, 28: 545292800, 29: 103750400, 30: 791398400, 33: 118227200, 34: 43430400, 35: 118227200, 37: 658694400, 38: 405350400, 39: 453606400, 40: 670758400, 41: 101337600, 42: 366745600, 45: 118227200, 46: 364332800, 53: 2441, 54: 970775, 57: 8143200, 65: 19302400, 72: 76049600, 79: 140545600, 80: 17305600, 106: 115814400}),
    (18, 3, {8: 56073472, 11: 99648640, 28: 2114577920, 30: 388460800, 32: 246588160, 33: 1219429120, 35: 459397120, 37: 1053911040, 38: 128360960, 43: 824212480, 45: 496554240, 49: 1006620160, 50: 1547087360, 51: 64180480, 52: 2867854080, 53: 7637, 54: 435435, 55: 4069280, 57: 5489120, 65: 43068480, 67: 82759040, 72: 322981120, 73: 151282560, 79: 217486080, 80: 594863360, 106: 253344000}),
    (-1, 1, {18: 9795968, 19: 441728, 20: 9916608, 27: 6651008, 29: 2026752, 32: 19591936, 34: 1351168, 35: 29387904, 37: 29050112, 38: 37157120, 39: 21956480, 40: 9120384, 42: 17902976, 43: 29050112, 45: 48642048, 46: 46953088, 48: 19591936, 49: 9795968, 51: 27361152, 52: 23307648, 53: 235, 54: 29029, 55: 130384, 64: 3643328, 67: 84448, 79: 5352704}),
],
60320: [
    (-1, 1, {11: 4, 28: 8, 30: 4, 32: 4, 36: 4, 58: 1, 65: 3}),
],
97875: [
    (50, 45, {18: 402752, 20: 2572416, 21: 506688, 24: 402752, 27: 607040, 30: 1818880, 33: 2338560, 39: 3715712, 40: 6885760, 41: 2130688, 42: 4157440, 43: 11406976, 44: 14109312, 45: 9588096, 46: 5638528, 47: 15356544, 48: 10601472, 49: 99, 60: 413888, 66: 675584, 86: 1611008, 98: 27811}),
    (5, 75, {11: 257520, 30: 844480, 31: 376768, 33: 298816, 35: 1455104, 36: 5248768, 37: 2962176, 38: 3949568, 39: 415744, 40: 740544, 41: 1143296, 42: 2598400, 43: 1208256, 45: 1818880, 46: 3403904, 48: 779520, 49: 25, 50: 9135, 69: 276080, 70: 259840, 76: 327936, 98: 47096}),
    (-1, 1, {5: 29232, 11: 348928, 20: 51968, 27: 169344, 29: 571648, 32: 233856, 34: 155904, 35: 701568, 36: 207872, 38: 2182656, 39: 1455104, 40: 415744, 41: 1481088, 42: 285824, 45: 779520, 47: 935424, 48: 1870848, 49: 13, 50: 1827, 70: 233856}),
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

def bounds(x):
    n = abs(x)
    T = [r for r in table if r[0]<=n]
    A,L,H,M = [],[],[],[]
    for j,f in zip(col,centralizers):
        row = [r[col.index(j)] for r in T]
        if j==1:
            l=h=n
            m=1
        elif j in (12,21):
            l=h=residue(n,7)
            m=1
        elif j==35:
            l=h=residue(n,29)
            assert abs(l)<=3
            m=1
        elif j in (20,32) and (n%13==0 or n==232000):
            l=h=residue(n,13)
            m=1
        else:
            m=n//gcd(n,D//f)
            h=(f-1)//m*m
            l=-h
        A.append(row)
        L.append(l)
        H.append(h)
        M.append(m)
    for i,r in enumerate(T):
        A.append(unit(len(T),i))
        L.append(0)
        H.append(n//r[0])
        M.append(1)
    while True:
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


if __name__=="__main__":
    assert set(proofs) <= excluded
    assert len(table)==len(row_indices)
    assert sum(r[0]**2//len(h) for r,h in zip(table,row_indices))==D-1
    for x in sorted(excluded):
        verify(x)
    at29()
    at7()

