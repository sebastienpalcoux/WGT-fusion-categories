"""Integer calculations for the Held group. Run with Python 3.11 or newer."""
from math import gcd
from itertools import product

D = 4030387200
P = D // 17
assert P == 2**10 * 3**3 * 5**2 * 7**3
divisors = sorted(2**a*3**b*5**c*7**d
                  for a,b,c,d in product(range(11),range(4),range(3),range(4)))
def signed(r,positive,negative):
    return [x for n in divisors for x in [n,-n] if x%17 == r
            and (x >= positive or x <= -negative)]
U = signed(1,2058,1920)
W = signed(7,1029+2*1920,1029+2058)
V = signed(8,1029+1920,1029)
print('Signed divisor counts',len(U),len(W),len(V))
pairs = {x+y for x in U for y in U}
assert not pairs.intersection(3*w-1-u for w in W for u in U)
assert [u for u in U if u%2] == [-4725,-15435]
assert [v for v in V if v%2] == [-1029,-11025]
remaining = [d for d in divisors if d%7 and d%17 in [1,2,15,16]]
assert all(gcd(d,1029)<=3 and d*1029<=P for d in remaining)
print('Pair sums',len(pairs),'and maximum remaining degree',max(remaining))

# A row with two conjugate characters gives their common data on the six
# rational columns. The pair at 1029 is used together, with value +1 at 17.
# degree per character, orbit size, value at 17 (0 in place of -rho_i),
# class indices 2,3,4,5,20,25 in the ordinary GAP table He.
data = [
(51,2,0,11,3,6,0,0,1),
(153,2,0,9,-7,0,3,1,0),
(680,1,0,56,8,14,-1,-1,-1),
(1029,2,0,-35,21,21,0,0,1),
(1275,1,0,75,27,15,0,0,0),
(1275,2,0,35,-21,15,0,0,0),
(1920,1,-1,64,0,21,0,0,1),
(4080,1,0,16,48,-6,0,0,-1),
(4352,1,0,128,0,14,8,0,-1),
(6272,1,-1,-64,0,35,8,0,0),
(6528,1,0,64,0,-15,0,0,0),
(7497,2,0,81,-7,0,3,1,0),
(7650,1,0,90,50,0,6,0,0),
(7650,2,0,90,-14,0,-3,-1,0),
(10880,1,0,-64,0,-1,8,0,-1),
(11475,2,0,-45,-45,0,0,0,0),
(11900,1,0,140,28,20,-7,1,0),
(13720,1,1,-56,56,-14,7,-1,1),
(14400,1,1,0,-64,0,6,0,1)]
idx = [2,3,4,5,20,25]
freq = [161280,21504,7560,504,12,15]
def check(n,tests,expected):
    special = n == 11025
    offset = data[3][3:] if special else [0]*6
    terms=[]
    for d,h,t,*v in data:
        weight = h if special or d==1029 else 1
        terms.append((d*weight, 1 if d==1029 else t*weight, [c*weight for c in v]))
    terms.sort(reverse=True)
    counts = [0]*(1+len(tests))
    def coefficient(i,degree,t,values):
        if degree == 0:
            if t==0:
                counts[0] += 1
                for s,index in enumerate(tests,1):
                    j=idx.index(index)
                    f=freq[j]
                    v=values[j]
                    if (D//f)*v%n or (special and 2*v*v>=f*f):
                        break
                    counts[s] += 1
            return
        if i == len(terms) or degree < terms[-1][0]:
            return
        d,u,w = terms[i]
        if i+1==len(terms):
            if degree%d or t!=u*(degree//d):
                return
            mult=[degree//d]
        else:
            mult=range(degree//d+1)
        for m in mult:
            coefficient(i+1,degree-d*m,t-u*m,
                        [v+m*c for v,c in zip(values,w)] if m else values)
    coefficient(0,n-1029 if special else n,0 if special else -1,offset)
    print('Degree',n,'successive counts',counts)
    assert counts == expected
check(4725,[25],[53,0])
check(15435,[2,3,4,5],[13820,730,118,19,0])
check(11025,[2,25,20],[621,54,5,0])
