"""The additional active-line check for the nine-vertex graph."""
from collections import Counter
from pathlib import Path
from runpy import run_path

graph = run_path(str(Path(__file__).with_name("twelve-graph.py")))
inputs, solutions, mm, mv, positions, members, motion = (
    graph[s] for s in ("inputs","solutions","mm","mv","positions","members","motion")
)

def check(model,sol):
    m,M,H,d,U,V,e,ad = model
    I,k,x,parts,P,b,sig,W,C,h,phase,tau = sol
    n = len(m)
    ph,t,R = sig
    pt = positions(m+tuple(w for r,w in U+V))
    ids = [i for i,g in enumerate(b) if i < t[i] and g in W
           and ph[i] and i not in motion(*sig)
           and min(h[j] for j in members(g)) == 4]
    assert len(ids) == 1
    i = ids[0]
    assert ph[i] == (1 if e == 3 else 2)
    J = [pt[j][0]-n for j in members(b[i])]
    assert all((U+V)[j][1] == 2 for j in J)
    A = tuple((U+V)[j][0] for j in J)
    B = tuple(tuple(2*r[j]//w for r in A) for j,w in enumerate(m))
    G = tuple(tuple(v-18*(j == l) for l,v in enumerate(r))
              for j,r in enumerate(mm(A,B)))
    y = mv(A,x)
    assert any(v%5 for v in y)
    if any(v%5 for v in mv(G,y)):
        return 0
    assert len(parts) == 10 and len(J) == 3
    assert all(g in b for g in parts if phase[next(members(g))] == 0)
    assert all(g in W and min(h[j] for j in members(g)) == 4
               and t[l] != l for l,g in enumerate(b) if l and not ph[l])
    assert I == (0,)
    if n == 5:
        # Kernel of G is spanned by (1,1,1).
        assert mv(G,(1,1,1)) == (0,0,0)
        assert any(r[0]*s[1] != r[1]*s[0] for r in G for s in G)
        assert tuple(map(abs,mv(B,(1,1,1)))) == (6,3,3,3,3)
    else:
        # Kernel of G consists of triples summing to zero.
        assert any(any(r) for r in G) and all(len(set(r)) == 1 for r in G)
        # Restrictions of B to (-a-b,a,b).
        R = tuple((y-x,z-x) for x,y,z in B)
        assert R[:3] == tuple((-u,-v) for u,v in reversed(R[3:]))
        assert sorted((abs(u),abs(v)) for u,v in R[:3]) == [(0,3),(3,0),(3,3)]
        assert all(u*v >= 0 for u,v in R)
    return n

if __name__ == "__main__":
    counts = Counter()
    for model in inputs():
        for sol in solutions(model):
            I,k,x,parts,P,b,sig,W,C,h,phase,tau = sol
            if len(I) == 1 and len(b) == 9:
                counts[check(model,sol)] += 1
    print([counts[i] for i in (0,5,6)])
    assert counts == {0:400,5:8,6:40}

