"""Late exclusions after the preliminary enumeration. See the indicated labels in Rank.tex."""
from fractions import Fraction as F
from itertools import product


def theorem(row):
    rank,m,k = row[:3]
    if rank > 74 or k != 5:
        return
    S = row[3:3+k]
    if S[:3] != (2,3,5):
        return
    i = 3+k
    edges = set(row[i+1:i+1+row[i]])
    i += 1+row[i]
    J = {p:j for p,j in zip(S,row[i:i+k]) if j}
    dense = row[i+k]
    low = row[i+k+1:i+2*k+1]
    q,Q = S[3:]
    def neighbours(p):
        return {e//p for e in edges if e%p==0}
    if (q,Q)==(11,17) and m>=3 and J=={5:1,11:1,17:1}:
        return 'five1117'
    if (q,Q)==(7,11) and m==6 and J=={5:1,11:1} and neighbours(7)=={2}:
        return 'mixed711moment'
    if q==7 and Q in (11,13) and J in ({7:1,Q:1},{7:2,Q:1}):
        if m==4 and (neighbours(5)=={2} or (Q==11 and {6,10,15}<=edges)):
            return 'mixtransfer75'
        if m==3 and Q==13 and J[7]==2 and neighbours(5)=={2}:
            return 'mixtransferthree'
    if (q,Q)==(7,11) and J in ({7:1,11:2},{7:2,11:2}) and m<=4 and neighbours(5)=={2}:
        return 'mixdouble75'
    if not neighbours(Q) and ((q,Q,m,J.get(q)) in (
            (7,13,1,1),(7,13,2,1),(7,17,1,2),(7,17,2,2),(11,13,4,1))
            and J=={5:1,q:J[q]}):
        return 'singleshort75'
    if ((q,Q)==(7,11) and m==6 and J=={11:1} and neighbours(5)=={2}
            and not neighbours(7) and dense%7):
        return 'mix6sparse75'
    if ((q,Q)==(7,11) and J=={5:1,7:2} and not neighbours(11) and dense%11):
        return 'double71175'
    if ((q,Q)==(7,17) and m==6 and J=={7:2,17:1} and low[1]>=11
            and not neighbours(5) and dense%5):
        return 'small517'


# These IDs document which preliminary rows use each theorem. Every
# exclusion is checked against the row's actual hypotheses above.
CHECKED={
    'five1117': (1174,1175,1176),
    'mixed711moment': (600,612),
    'mixdouble75': (591,596),
    'mixtransfer75': (588,592,597,604,607,782,790,804),
    'mixtransferthree': (789,),
    'singleshort75': (751,752,753,913,914,1108,1109),
    'mix6sparse75': (587,),
    'double71175': tuple(range(575,585)),
    'small517': (877,),
}


def separate(rows):
    assert len(rows)==1914
    active=[]
    by_index={i:label for label,ids in CHECKED.items() for i in ids}
    assert sum(map(len,CHECKED.values()))==len(by_index)
    for i,row in enumerate(rows):
        if i in by_index:
            assert theorem(row)==by_index[i], (i,row,by_index[i])
        else:
            active.append((i,row))
    assert len(active)+len(by_index)==len(rows)
    return CHECKED,active


def verify1113(rows, codes):
    """Re-use all lifted H5 quartets, not a hand-selected list of residues."""
    assert len(rows)==6
    primes=(5,11,13)
    pairs=[(a,b,s) for a,b,s in product(range(6,66),range(11,71),(-1,1))
           if all((2**a*3**b*(715//p)+s)%p==0 for p in primes)]
    assert len(pairs)==15 and all(s==1 and a%4==2 for a,b,s in pairs)
    assert all(pow(b,60,p)==1 for b in (2,3) for p in primes)
    bounds=[]
    for row in rows:
        coords=[codes[d] for d in row]
        assert sum(x==0 for x,y,c in coords)==1
        assert max(x for x,y,c in coords)>=5
        assert sum(c%13!=0 for x,y,c in coords)==1
        assert sum(c%11!=0 for x,y,c in coords)<=2
        for a,b,_ in pairs:
            vals=sorted((715//c)*2**((a-x)%60 if x>=4 else a-x)
                       *3**((b-y)%60 if y>=3 else b-y) for x,y,c in coords)
            bounds.append(vals)
    minima=tuple(map(min,zip(*bounds)))
    assert minima[:2]==(83886080,3690987520)
    print('Packets 5,11,13 with beta >= 11   tests',len(bounds),
          'first two denominator bounds',*minima[:2])


def verify_bounds():
    """Small exact inequalities used in the final five-prime arguments."""
    # Lowest packet denominators by centered inverse.
    for p,j,bound in [(7,1,42),(7,2,42),(11,1,55),(11,2,55),(13,1,52),(17,1,102)]:
        for q in range(2,bound//p):
            a=(pow(q,-1,p)+p//2)%p-p//2
            if p==7 and q in (3,4):
                assert abs(a)==2
            else:
                assert abs(a)>2 if j==2 else a*a>p-3
    M=4*9*5*7*11
    assert F(2,28)>F(2,42)+F(1,M)
    assert F(1,28)>F(2,63)+F(1,M)
    assert F(7,28*56)>F(1,231)+F(1,M)
    assert F(28*56*224,49)<M
    # The count lower bounds at the packet primes of index one.
    for p,h in [(5,4),(11,4),(13,4),(17,5)]:
        for n in range(3,h):
            assert not any(sum(a*a for a in z)==p-1 and any(a%2 for a in z)
                           for z in product(range(1,5),repeat=n))
    w=F(1,64)
    def c(b):
        return w-F(1,b*b)
    L0=12*(c(14)+c(98))
    A=F(6,16)+F(1,5)+F(1,11)+F(1,(8*9*385)**2)
    A+=F(12,14**2)+F(12,98**2)+F(3,24**2)+F(3,40**2)+22*w-1
    assert A<F('0.07922') and F('0.07922')-2*c(12)<F('0.06186')
    assert F('0.06186')<min(27*c(28)-L0,9*c(28)-L0/6,6*c(14))
    assert F('0.07922')<24*c(98)-L0+min(2*c(12)+c(14),c(42)+c(12))
    for j in (1,2):
        B=F(1,10**8)+F(4,16)+F(j,7)+F(2,11)+(47-7*j)*w-1
        bound=F('0.19968') if j==1 else F('0.23316')
        assert B<bound
        for x in range(3):
            assert bound<F('0.1668')+max(6,2*x+2*j)*c(42)+2*x*c(6)+(x>0)*c(12)
    assert c(42)+c(6)>0
    assert F('0.19972')<17*c(10)+3*c(40)+6*c(42)+4*c(6)+2*c(12)
    for q,p,j,m in ((7,13,1,2),(7,17,2,2),(11,13,1,4)):
        A=F(1,10**8)+F(m,16)+F(1,5)+F(j,q)+(68-m-q*j)*w-1
        assert A<(2*p-1)*(w-F(1,p**4))
    print('Packet bounds, mixed moments and sparse-prime allowances   verified')
