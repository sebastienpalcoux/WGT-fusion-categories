"""Check all surviving intersection matrices in physical (unsigned) coordinates."""
from collections import Counter
from itertools import permutations

two=((0,4),(4,1))
cases=[
    ((180,-315),two),
    ((140,2205),two),
    ((140,105),two),
    ((180,-315,210,210),((0,4,0,0),(4,5,-2,-2),(0,-2,0,0),(0,-2,0,0))),
    ((140,315,315,210),((0,4,4,0),(4,1,1,-2),(4,1,1,-2),(0,-2,-2,4)))
]


def action(d,K):
    # Physical coefficients, on vectors constant at repeated degrees.
    absd=tuple(map(abs,d))
    order=sorted(set(absd))
    rows={}
    for i,a in enumerate(absd):
        r=tuple(sum(K[i][j]*(1 if d[i]*d[j]>0 else -1)
                    for j,b in enumerate(absd) if b==degree) for degree in order)
        if a in rows:
            assert rows[a]==r
        rows[a]=r
    return tuple((a,rows[a]) for a in order)


def classify(line):
    m,*v=map(int,line.split())
    assert len(v)==2*m+m*m
    d=v[:m]
    r=v[m:2*m]
    K=[v[(2+i)*m:(3+i)*m] for i in range(m)]
    actual=sorted(abs(a) for a,t in zip(d,r) for _ in range(t))
    matches=[label for label,k in cases if sorted(map(abs,label))==actual]
    assert len(matches)==1,(d,r,K)
    label=matches[0]
    k=dict(cases)[label]
    assert label[0]==d[0] and r[0]==1,(d,r,K)
    assert action(label,k)==action(d,K),(d,r,K)
    return label


if __name__=='__main__':
    totals=Counter()
    for mode in ('fixed','moving'):
        for name in ('principal','3','7'):
            with open(mode+'-'+name+'.covers') as f:
                assert not f.read().strip()
        with open(mode+'-5.covers') as f:
            hits=Counter(classify(line) for line in f)
        print(mode,'at five',sum(hits.values()),dict(hits))
        totals.update(hits)
    assert set(totals)==set(dict(cases))
    print('all five listed actions verified')
