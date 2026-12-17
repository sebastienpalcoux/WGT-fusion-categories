"""Seven fixed positions for eight fours. Bit indices denote positions."""
from itertools import combinations, combinations_with_replacement, permutations


def cube():
    # Cube vertices have binary indices 1,...,7.
    edges = [(1 << i) | (1 << j) for i,j in combinations(range(1,8),2)]
    planes = [sum(1 << x for x in range(1,8) if (x & a).bit_count() % 2)
              for a in range(1,7)]
    triples = [sum(1 << i for i in E) for E in combinations((1,2,4,7),3)]
    triples.append((1 << 3) | (1 << 5) | (1 << 6))
    count = 0
    for h in range(7):
        for row in combinations_with_replacement(planes+triples,h):
            missing = [e for e in edges if not any(m & e == e for m in row)]
            if h+len(missing)>6:
                continue
            assert h+len(missing)==6
            count += 1
            masks = (*row,*missing)
            # If one prime alone divides both degrees of the pair
            # and the other divides neither, the first prime power
            # must be larger than the second.
            incompatible = [0]*6
            for e in edges:
                common = [i for i,m in enumerate(masks) if m & e == e]
                if len(common)==1:
                    incompatible[common[0]] |= sum(1 << i for i,m in enumerate(masks)
                                                   if not m & e)
            for order in permutations(range(6),4):
                larger = 0
                for i in order:
                    if incompatible[i] & larger:
                        break
                    larger |= 1 << i
                else:
                    raise AssertionError((masks,order))
    assert count==31
    print('Eight odd positions, six odd primes   support covers',count,
          '  four small activity factors 0')


def rectangles():
    # Odd indices 0,1,2 and even indices 3,4,5,6.
    rect = []
    extra = [7]
    for i in range(3):
        odd = 7 ^ (1 << i)
        x = 1 | (2 << i)
        rect.extend([odd | (x << 3), odd | ((15^x) << 3)])
        extra.append(odd)
        extra.extend((1 << i) | (8 << j) for j in range(4))
    rows = list(combinations_with_replacement(rect,5))
    rows.extend(S+(z,) for S in combinations_with_replacement(rect,4) for z in extra)
    count = 0
    for row in rows:
        X = tuple(sum(((m >> i) & 1) << j for j,m in enumerate(row)) for i in range(7))
        pairs = [(X[i] & X[j],31 ^ (X[i] | X[j])) for i in range(3) for j in range(i+1,7)]
        if any(not x for x,y in pairs) or any(x==31 for x in X[3:]):
            continue
        count += 1
        for order in permutations(range(5),4):
            earlier=0
            for i in order:
                if any(x == 1<<i and y & earlier for x,y in pairs):
                    break
                earlier |= 1<<i
            else:
                raise AssertionError((row,order))
        for a,b in permutations(range(5),2):
            J = (1 << a) | (1 << b)
            if any(x == 1 << a and y >> b & 1 for x,y in pairs):
                continue
            for i,j in combinations((z for z in range(5) if J >> z & 1 == 0),2):
                sparse = (1 << i) | (1 << j)
                if any(not x & ~J and y & sparse for x,y in pairs):
                    continue
                raise AssertionError((row,a,b,i,j))
    assert count==24
    print('Four odd positions, five odd primes   support covers',count,
          '  four small activity factors 0, two packets and two large prime powers 0')


def verify():
    cube()
    rectangles()


if __name__=='__main__':
    verify()

