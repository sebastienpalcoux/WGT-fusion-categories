"""All isolated packet indices for 5,7,13 over two additional primes."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd
from more import period, lift_quartets
from pairs import centered
from tight13 import two_patterns


def verify():
    L = period(36)
    assert 16*(2**36-1)%L == 27*(3**36-1)%L == 0 and L%455 == 0
    reps = {}
    for a,b,c in product(range(40),range(39),(1,5,7,13,65,91)):
        d = (2**a*3**b*c)%L
        assert d not in reps
        reps[d] = (a,b,c)

    for J,j in product((2,1),range(1,5)):
        index = {5:1,7:J,13:j}

        def k(d,p):
            return centered(-index[p]*d,p)

        def valid(d):
            a,b,c = reps[d]
            if (a>0)+(b>0)+sum(c%p==0 for p in index)<2:
                return False
            return abs(k(d,7))<=2 and abs(k(d,13)) in {
                1:(0,1,2,3),2:(0,1,2,4),3:(0,1,2,3),4:(0,1,4)}[j]

        odd,even = set(),set()
        for d in reps:
            if abs(k(d,5))==1 and valid(d):
                (odd if d%2 else even).add(d)
        pairs = defaultdict(list)
        for x,y in product(odd,even):
            if gcd(x,y,3*91)>=3:
                pairs[(1-k(x,5)*x-k(y,5)*y)%L].append((x,y))
        quartets = set()
        for pool in (odd,even):
            for z,w in combinations_with_replacement(pool,2):
                for x,y in pairs.get((k(z,5)*z+k(w,5)*w)%L,()):
                    r = tuple(sorted((x,y,z,w)))
                    if gcd(*r,6*91)>1 or min(gcd(u,v,L) for u,v in combinations(r,2))<3:
                        continue
                    if any(sum(k(d,5)*k(d,p) for d in r)!=-t or
                           sum(k(d,p)**2 for d in r)>t*(p-t)
                           for p,t in ((7,J),(13,j))):
                        continue
                    if J==2:
                        common = [d for d in r if d%7]
                        if len(common) not in (1,2) or len(set(common))!=1:
                            continue
                    else:
                        moving = [d for d in r if k(d,13)%j]
                        if len(moving) not in (0,j) or len(set(moving))>1:
                            continue
                        if j>1 and not moving and sum(k(d,13)**2 for d in r)+j>j*(13-j):
                            continue
                    quartets.add(r)

        if J==2:
            assert len(quartets)==(6,8,12,5)[j-1]
            remaining = defaultdict(list)
            for d in reps:
                if d%5==0 and valid(d):
                    t = 2 if abs(k(d,7))==1 else 1
                    remaining[t*k(d,7)*d%L].append((d,t))
            for r in quartets:
                common = tuple(d for d in r if d%7)
                assert len(common)*abs(k(common[0],7))==2
                need = (2-sum(k(d,7)*d for d in common))%L
                for v,places in remaining.items():
                    for d,t in places:
                        if t!=1:
                            continue
                        for e,u in remaining.get((need-v)%L,()):
                            R = common+(d,)+(e,)*u
                            if len(R)!=4:
                                continue
                            if gcd(*R,6*65)>1 or min(gcd(x,y,L) for x,y in combinations(R,2))<4:
                                continue
                            assert sum(k(x,7)*k(x,13) for x in R)!=-2*j
            print("Indices",J,j,"quartets",len(quartets),"seven-extensions 0")
            continue

        crt = [(a,b,e) for a,b,e in product(range(12),range(12),(-1,1))
               if all((e*t*2**a*3**b*(455//p)+1)%p==0 for p,t in index.items())]
        alpha,beta,sign = ((0,4,-1),(1,11,1),(4,8,-1),(2,6,-1))[j-1]
        assert crt==[(alpha,beta,sign)]
        rows = lift_quartets(sorted(quartets),13,36)
        assert all(r.count(d)==1 or (j==2 and abs(k(d,13))==1)
                   for r in rows for d in r)
        balanced = [r for r in rows if sum(k(d,5) for d in r)==0]
        used = lambda r: sum(k(d,7)**2 for d in r)
        assert all(used(r) in (1,5) for r in balanced)
        more = {s*2**a*3**b*c%L
                for s,a,b,c in product((-1,1),range(40),range(39),(5,65))}
        assert all((1-sum(k(d,7)*d for d in r))%L not in more
                   for r in balanced if used(r)==5)
        last = [tuple(sorted(reps[x] for x in r)) for r in balanced if used(r)==1]
        first = [((0,0,91),(2,0,91),(4,1,13),(7,0,7)),
                 ((0,2,91),(1,1,91),(4,1,13),(7,0,7)),
                 ((0,2,91),(1,4,13),(3,4,7),(6,0,91))]
        if j<=2:
            first.append(((0,36,91),(2,0,91),(4,1,7),(6,36,1)))
        assert sorted(last)==sorted(first)
        sizes = tuple(map(len,(quartets,rows,balanced,last)))
        assert sizes==((24,20,10,4),(26,22,11,4),(16,12,7,3),(16,12,7,3))[j-1]
        print("Indices",J,j,"quartets",sizes)
    two_patterns()


if __name__ == '__main__':
    verify()
