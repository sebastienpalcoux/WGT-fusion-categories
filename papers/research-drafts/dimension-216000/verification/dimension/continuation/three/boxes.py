"""Three-prime ledger below the 216000-square frontier.

The scan addresses the three-prime part of divisibility by a minimal
obstruction. A survivor is just a valuation pattern not removed by
these tests. It does not assert the existence of any category.
"""
from collections import Counter
from csv import writer
from itertools import combinations, product
from math import prod
from pathlib import Path

LIMIT = 216000**2
FIVE_CAP = 25


def reason(support, exponents, positive):
    p,q,r = support
    a,b,c = exponents
    val = dict(zip(support,exponents))
    if positive and p!=2:
        return 'red:small2'
    if min(exponents)<5:
        return 'prop:three-four'
    if val.get(3)==5:
        return 'prop:three-three-five'
    if p==2:
        delta = a-int(positive)
        if delta==4:
            return 'prop:three-four + preceding dyadic argument'
        if delta==5:
            return 'prop:three-two-five'
        if not positive and a in (6,7):
            return 'prop:three-two-six'
        if positive and a==7 and (support!=(2,3,5) or min(b,c)<12):
            return 'three-family:positive-six'
    if val.get(5)==5 and r>5:
        return 'new:oddcompanion'
    if val.get(7)==5:
        return 'new:three-seven' if r==7 else 'new:oddcompanion'
    if p==2 and a in (8,9) and r>=11:
        return 'later:larger'
    if p==2 and a==8 and r>=7 and positive:
        return 'new:sixteen'
    if p==2 and not positive and a in (8,9) and r==7:
        if not any(16*pow(q,j,r)%r in (1,r-1) for j in range(1+(q==3),b//2+1)):
            return 'new:sixteen'
    if support==(2,3,7) and positive and a==9 and b<=7 and c<=7:
        return 'seven:twice-end + three-family:seven-lift'
    if support!=(2,3,5):
        return None
    if c==5 and a<=FIVE_CAP+positive:
        return 'new:quintic-five'
    if positive and a==8 and b in (6,7):
        return 'prop:positive-seven'
    if a<8 or b<6 or c<6:
        return None
    if not positive:
        if a in (8,9) and b in (6,7):
            return "f15:ordinary"
        return {(10,6,6):'next:exclude-forty',
                (11,6,6):'eleven:end',
                (10,7,6):'twelve:ordinary-end',
                (8,8,6):'nine:ordinary-end'}.get(exponents)
    return {(9,6,6):'prop:positive8-obstruction + dim:posten + red:pos-no-H + core:finishthree',
            (9,7,6):'new:positive-done',
            (9,6,7):'ten:excluded',
            (10,6,6):'next:pos9excluded',
            (11,6,6):'p10:end',
            (10,7,6):'twelve:positive',
            (8,8,6):'nine:positive-end'}.get(exponents)


def antichain(support, modes):
    # For the listed small supports all decisions have stabilized by these
    # exponents. The value at each cap represents the whole remaining ray.
    assert support in ((2,3,5),(2,3,7),(2,5,7))
    caps = (FIVE_CAP+2,12,12)
    small = []
    for e in product(*(range(5,b+1) for b in caps)):
        if any(all(x<=y for x,y in zip(t,e)) for t in small):
            continue
        if any(reason(support,e,pos) is None for pos in modes):
            small.append(e)
    return small


def ceilings(bad):
    infinity = float("inf")
    # Each maximal allowed upper bound is infinite, or one less than
    # the corresponding coordinate of a minimal omitted profile.
    opts = [sorted({q-1 for q in col}|{infinity}) for col in zip(*bad)]
    def safe(x):
        return all(any(a<b for a,b in zip(x,y)) for y in bad)
    out=[]
    for v in product(*opts):
        if not safe(v):continue
        if any(t!=infinity and safe(v[:i]+(t+1,)+v[i+1:]) for i,t in enumerate(v)):continue
        out.append(v)
    for v in product(*opts):
        assert safe(v)==any(all(a<=b for a,b in zip(v,w)) for w in out)
    return out

def verify():
    assert (2*3*23)**5 >= LIMIT
    primes = [2,3,5,7,11,13,17,19]
    rows = []
    for S in combinations(primes,3):
        low = prod(S)**5
        if low>=LIMIT:
            continue
        ranges = []
        for p in S:
            e = 5
            while low*p**(e-5)<LIMIT:
                e += 1
            ranges.append(range(5,e))
        for exponents in product(*ranges):
            M = prod(p**e for p,e in zip(S,exponents))
            if M>=LIMIT:
                continue
            ord_case = reason(S,exponents,False)
            pos_case = reason(S,exponents,True)
            assert ord_case and pos_case, (S,exponents,M)
            rows.append((M,S,exponents,ord_case,pos_case))
    assert len(rows)==len({row[0] for row in rows})
    rows.sort()
    print('Candidate M below frontier after minimum exponent five',len(rows))
    count = Counter(row[1] for row in rows)
    for s in sorted(count):
        print(s,count[s])
    for i,kind in ((3,'ordinary'),(4,'positive')):
        print(kind)
        for r,n in sorted(Counter(row[i] for row in rows).items()):
            print(n,r)
    with Path(__file__).with_name('boxes.csv').open('w',newline='') as output:
        csv = writer(output,lineterminator='\n')
        csv.writerow(('M','p','q','r','v_p','v_q','v_r','ordinary','positive'))
        for M,S,e,ord_case,pos_case in rows:
            csv.writerow((M,*S,*e,ord_case,pos_case))
    for s in ((2,3,5),(2,3,7),(2,5,7)):
        for mode,kinds in [('ordinary',[False]),('positive',[True]),('joint',[False,True])]:
            print(s,mode,antichain(s,kinds))
        print(s,'maximal safe boxes',ceilings(antichain(s,[False,True])))
    assert LIMIT==2**12*3**6*5**6
    assert (12,6,6) in antichain((2,3,5),[False,True])
    print('First open case is an undominated pattern')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    verify()
