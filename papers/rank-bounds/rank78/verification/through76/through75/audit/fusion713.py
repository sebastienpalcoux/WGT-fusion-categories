"""A rank-independent obstruction from fusion products on the four signed triples.

This standalone calculation begins with Theorem sq:odd71376. The full
census verifies its input triples separately in odd713.py. Here the
three diagonal S-entries are determined by the three linear equations.
"""
from itertools import combinations, combinations_with_replacement, product
from math import gcd, lcm, prod

TRIPLES=((-351,-105,455),(-105,-91,195),(-2275,-351,2625),(-2835,-91,2925))
PAIR=tuple(combinations(range(3),2))


def candidates(triple):
    d=tuple(map(abs,triple))
    rng=[range(1,gcd(d[i],d[j])) for i,j in PAIR]
    for u in product(*rng):
        # Q[X][0] is the vacuum character, Q[X][1+Z] = S_XZ / d_Z.
        Q=[[x,0,0,0] for x in d]
        for (i,j),e in zip(PAIR,u):
            g=gcd(d[i],d[j])
            Q[i][1+j]=(d[i]//g)*(g-2*e)
            Q[j][1+i]=(d[j]//g)*(g-2*e)
        for i,row in enumerate(Q):
            rem=-sum(a*x for a,x in zip((1,*triple),row))
            # The diagonal coordinate is still zero.
            value,r=divmod(rem,triple[i])
            if r or not -d[i]<value<d[i] or value%2!=1:break
            row[1+i]=value
        else:
            assert not any(moments(triple,Q,1))
            yield tuple(tuple(row) for row in Q)


def moments(triple,Q,k):
    for columns in combinations_with_replacement(Q,k):
        yield sum(a*prod(z) for a,*z in zip((1,*triple),*columns))


def choices(low,h):
    # M=2^a 3^b 5^c 7 13, low | M and 2M | h.
    assert h and not h%(2*low)
    high=[]
    for p in (2,3,5):
        u=1
        values=[]
        while h%(2*u)==0:
            values.append(u)
            u*=p
        high.append(values)
    for A,B,C in product(*high):
        M=A*B*C*7*13
        if M%low or h%(2*M):continue
        for j,s in product((1,2,3,4),(-1,1)):
            if (M//7-s)%7==0 and (j*(M//13)-s)%13==0:
                yield M,j,s


def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    result=[]
    kept=[]
    for t in TRIPLES:
        assert sum(t)==-1
        low=lcm(8*9*5*7*13,*t)
        possible=prod(gcd(t[i],t[j])-1 for i,j in PAIR)
        linear=list(candidates(t))
        quad=[Q for Q in linear if all(z>=0 and z%(2*low)==0 for z in moments(t,Q,2))]
        cubic=[Q for Q in quad if all(z>=0 and z%(2*low)==0 for z in moments(t,Q,3))]
        last=[]
        for Q in cubic:
            h=gcd(*moments(t,Q,2),*moments(t,Q,3))
            last.extend((t,Q,h,*case) for case in choices(low,h))
        kept.extend(last)
        result.append((possible,len(linear),len(quad),len(cubic),len(last)))
        print(t,'base',low,'counts',*result[-1])
    assert result==[(816,160,2,2,0),(1008,288,7,2,1),
                    (4176,606,0,0,0),(3168,130,0,0,0)]
    item,=kept
    t,Q,h,M,j,s=item
    assert t==TRIPLES[1] and (h,M,j,s)==(4717440,65520,3,1)
    assert Q==((105,-51,-75,-63),(91,-65,-89,-77),(195,-117,-165,-141))
    print('Unique surviving block',item)
    values=[]
    for i,row in enumerate(Q):
        diag=row[1+i]
        sign=1 if t[i]>0 else -1
        total=row[0]+diag+3*sum(row[1+q] for q in range(3) if q!=i)
        values.append(total+8*sign)
    assert values==[-368,-432,-784] and max(values)<0
    print('Sixteen times the three possible multiplicities',*values)
    print('No admissible odd block.')


if __name__=='__main__':verify()

