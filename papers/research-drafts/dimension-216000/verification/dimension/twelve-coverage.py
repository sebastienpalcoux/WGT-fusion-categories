"""Local ternary lists for the uniform case. Run beside twelve-hom.py."""
from pathlib import Path
from runpy import run_path
from collections import Counter

hom=run_path(str(Path(__file__).with_name("twelve-hom.py")))
profiles=hom["profiles"]
dot,mv,gauss,eye=(hom[k] for k in ("dot","mv","gauss","eye"))

def possible(j,e,A,Z):
    n=len(A)
    rows=Z+[tuple(e*y-9*(k==j) for k,y in enumerate(A[j]))]
    return any(x[j] for x in gauss(rows,n))

def run():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    totals=Counter()
    for count,(m,M,a,U,V,f) in enumerate(profiles(),1):
        n=len(a)
        c=mv(M,a)
        C=M+tuple(r for r,t in U+V)
        assert len(C)==len(f)
        Z=[r for r,y in zip(C,f) if not y%32]
        Z+=[r for r,y in zip(eye(n),a) if not y%32]
        for e in range(1,5):
            if not all(x%5 in (0,e*y%5) for x,y in zip(c,a)):
                continue
            marks=[j for j in range(n) if a[j]==4 and c[j]%5]
            if not marks:continue
            totals[0,e]+=1
            if not any(possible(j,e,M,Z) for j in marks):continue
            totals[1,e]+=1
            outside=any(y%5 and not x%5 for x,y in zip(c,a))
            phases={1 if j<len(U) else -1 for j,y in enumerate(f[n:]) if y%5}
            assert outside==(e in (1,4))
            assert phases==({1,-1} if outside else {1} if e==3 else {-1})
    assert count==363
    print("Full-rank systems",count)
    print("e, before defect zero, after defect zero")
    for e in range(1,5):
        print(e,totals[0,e],totals[1,e])
    assert [totals[0,e] for e in range(1,5)]==[50,80,74,54]
    assert [totals[1,e] for e in range(1,5)]==[47,78,72,54]
    print("Neutral support and both phase tests passed.")
if __name__=="__main__":
    run()

