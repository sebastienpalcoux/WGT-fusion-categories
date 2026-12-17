"""Check degree totals and physical actions, including repetitions."""
from collections import Counter
from pathlib import Path

numbers={'fixed':(22436,4564,528),
         'fixedpair':(452,96,4),
         'doublepair':(160,0,0)}
matrices={'fixed.raw':9423,'moving.mat':245,'fixed.mat':561,
          'fixedpair.mat':252,'doublepair.mat':400}
actions={
    (140,2205):((0,4),(4,1)),
    (140,315,315,210):((0,4,4,0),(4,1,1,-2),(4,1,1,-2),(0,-2,-2,4))
}

def action(d,K):
    # Principal matrix on vectors constant on repeated unsigned degrees.
    absolute=list(map(abs,d))
    degrees=sorted(set(absolute))
    vals={}
    for i,a in enumerate(absolute):
        row=tuple(sum(K[i][j]*(1 if d[i]*d[j]>0 else -1)
                      for j,b in enumerate(absolute) if b==degree)
                  for degree in degrees)
        if a in vals:
            assert vals[a]==row
        vals[a]=row
    return tuple((a,vals[a]) for a in degrees)

def verify(line):
    m,*v=map(int,line.split())
    assert len(v)==2*m+m*m
    d=v[:m]
    w=v[m:2*m]
    K=[v[(2+i)*m:(3+i)*m] for i in range(m)]
    actual=sorted(abs(a) for a,t in zip(d,w) for _ in range(t))
    labels=[key for key in actions if sorted(key)==actual]
    assert len(labels)==1
    key=labels[0]
    assert key[0]==d[0] and w[0]==1
    assert action(key,actions[key])==action(d,K)
    return key

for name,n in matrices.items():
    assert sum(1 for _ in open(name))==n
for mode,counts in numbers.items():
    for p,n in zip((3,5,7),counts):
        stem=mode+'-'+str(p)
        assert sum(1 for _ in open(stem+'.degrees'))==n
        lines=Path('dyadic-'+stem+'.covers').read_text().splitlines()
        if mode=='fixedpair' and p==5:
            hits=Counter(verify(line) for line in lines)
            print('Intersections at five',hits)
            assert hits=={label:24 for label in actions}
        else:
            assert not lines
print('All matrix and degree totals and actions verified.')
