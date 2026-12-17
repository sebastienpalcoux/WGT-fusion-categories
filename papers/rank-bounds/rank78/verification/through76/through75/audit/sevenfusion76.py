"""Six fours on {2,3,5,7} with a packet at seven, without a rank cutoff.

Inputs are the form and congruences in the proof of sq:seven-profile.
The character-table tests use the fusion moments of sq:fusion713.
"""
from collections import defaultdict
from itertools import product
from math import gcd, lcm, prod
from fusion713 import candidates, moments, PAIR


def val(m,p):
    assert m>0
    a=0
    while m%p==0:
        m//=p
        a+=1
    return a


def lift(n,old,seed):
    a=val(5**n-1,3)
    b=val(3**n-1,5)
    R=3**a*5**b*gcd(3**n-1,5**n-1)
    assert R%105==0
    assert pow(3,a+n,R)==pow(3,a,R) and pow(5,b+n,R)==pow(5,b,R)
    if seed is not None:
        olda=val(5**old-1,3)
        oldb=val(3**old-1,5)
        assert olda<=a and oldb<=b and n%old==0

    def reps(p,i,base):
        # An old representative below its threshold is exact.
        h=a if p==3 else b
        if seed is None:
            return range(base,n+h)
        r=olda if p==3 else oldb
        if i<r:
            return [i]
        return [j for j in range(r,n+h) if (j-i)%old==0]

    initial=product((-1,1),(-1,1),(-1,1),(0,),(0,),(0,),(0,))
    out=set()
    for e,f,g,V,U,R0,S in (initial if seed is None else seed):
        table=defaultdict(set)
        for r,s in product(reps(3,R0,2),reps(5,S,1)):
            z=g*pow(3,r,R)*pow(5,s,R)%R
            if (z+1)%7==0 and s%12!=4:
                table[z].add((r,s))
        for v,u in product(reps(5,V,1),reps(3,U,1)):
            x=e*7*pow(5,v,R)%R
            y=f*7*pow(3,u,R)%R
            if (x+1)%3 or (y+1)%5 or v%36!=4:
                continue
            if u<a and u<5:
                continue
            for r,s in table[(-1-x-y)%R]:
                out.add((e,f,g,v,u,r,s))
    print('n, A, B, number of residues',n,a,b,len(out))
    return out


def triples():
    old,seed=1,None
    for n,count in zip((36,108,324,972,2916,8748),(9,27,12,4,4,2)):
        seed=lift(n,old,seed)
        assert len(seed)==count
        old=n
    assert seed=={(-1,-1,1,4,5,5,2),(-1,1,-1,4,7,7,1)}
    for e,f,g,v,u,r,s in sorted(seed):
        assert max(r,u)<val(5**old-1,3)
        y=f*7*3**u
        # The actual exponent v exceeds s, so s is the valuation below.
        assert s==val(abs(1+y),5)
        z=g*3**r*5**s
        x=-1-y-z
        assert x==e*7*5**v
        yield (x,y,z)


def choices(low,h):
    assert h>0 and h%(2*low)==0
    for i,j in product(range(3,val(h,2)),range(5,val(h,3)+1)):
        M=2**i*3**j*625*7
        if M%low==0 and h%(2*M)==0 and M//7%7 in (1,6):
            yield M


def tests(t):
    low=lcm(8*9*625*7,*t)
    stats=[prod(gcd(t[i],t[j])-1 for i,j in PAIR)]
    kept=list(candidates(t))
    stats.append(len(kept))
    for k in (2,3,4):
        kept=[Q for Q in kept if all(z>=0 and z%(2*low)==0 for z in moments(t,Q,k))]
        stats.append(len(kept))
    last=[]
    for Q in kept:
        h=gcd(*moments(t,Q,2),*moments(t,Q,3))
        last.extend((t,Q,M) for M in choices(low,h))
    stats.append(len(last))
    print(t,'base',low,'counts',*stats)
    return stats,last


def other(t,Q,M,y):
    # X has d_X=1701. Compute its row over a different set L_i.
    # The entry at Y is known. Enforce linear orthogonality and
    # the single quadratic condition for W=(X,X).
    i=1
    j=2-y
    D=abs(t[i])
    g=gcd(D,t[j])
    valid=[]
    for e in range(1,g):
        row=list(Q[i])
        row[j+1]=D//g*(g-2*e)
        row[i+1]=0
        a,b=divmod(-sum(c*z for c,z in zip((1,*t),row)),t[i])
        if b or abs(a)>=D or a%2==0:
            continue
        row[i+1]=a
        valid.append(tuple(row))
    last=[row for row in valid if all(z>=0 and z%(2*M)==0 for z in moments(t,(row,),2))]
    print('Y signed degree',t[y],'alternative row counts',len(valid),len(last))
    assert len(valid)==(68 if y==0 else 3) and last==[Q[i]]


def verify():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    tt=list(triples())
    assert tt==[(-4375,-1701,6075),(-4375,15309,-10935)]
    results=[tests(t) for t in tt]
    assert [s for s,_ in results]==[[34848,7344,3,3,2,1],[52464,12496,0,0,0,0]]
    (t,Q,M),=results[0][1]
    assert M==17010000
    assert Q==((4375,-485,-625,-525),(1701,-243,-299,-259),(6075,-729,-925,-785))
    print('Unique character block',t,Q,M)
    for y in (0,2):
        other(t,Q,M,y)
    row=Q[1]
    totals=[row[0]+row[1+y]+3*sum(row[1+i] for i in range(3) if i!=y) for y in range(3)]
    assert totals==[-216,-104,-184] and max(totals)<-8
    print('Odd sums of the row at X with degree 1701',*totals)
    print('No admissible character table.')


if __name__=='__main__':
    verify()

