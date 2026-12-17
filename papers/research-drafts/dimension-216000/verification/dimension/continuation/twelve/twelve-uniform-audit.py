"""Second implementation of the finite search, from the 12 models and C.

Enumerates exact covers by admissible tau-orbits of parts, tries x in
F5^n by direct substitution, and uses separate dyadic elimination and
coloured directed graph automorphism code. Compares sets before pruning.
"""
from runpy import run_path
from pathlib import Path
from collections import Counter, defaultdict
from itertools import product,combinations
from functools import lru_cache

U=run_path(str(Path(__file__).with_name("twelve-uniform-graph.py")))

@lru_cache(None)
def elems(mask):
    return tuple(i for i in range(mask.bit_length()) if mask >> i & 1)

def pair(tau,q):
    return sum(1<<tau[i] for i in elems(q))

def val(row,q,degrees,h):
    a=b=0
    for j in elems(q):
        z=row[j]
        d=degrees[j]
        if z==0:a+=d
        elif z==1:b+=d
        else:a-=d;b-=d
    if a%h or b%h:return -1
    return a//h%2 + 2*(b//h%2)

def covers(C,ph,tau,degrees,h):
    valid={}
    items=[]
    N=len(ph)
    for s in range(3):
        ids=[i for i,v in enumerate(ph) if v==s]
        for r in range(1,len(ids)+1):
            for idx in combinations(ids,r):
                if len(idx)>1 and any(h[i]==32 for i in idx):continue
                q=sum(1<<i for i in idx)
                vals=tuple(val(row,q,degrees,d) for row,d in zip(C,h))
                if -1 not in vals and len({vals[i] for i in idx})==1:
                    valid[q]=vals
    def compatible(i,j):
        return (len({valid[i][v] for v in elems(j)})==1 and
                len({valid[j][v] for v in elems(i)})==1)
    for q in valid:
        u=pair(tau,q)
        if u==q:items.append((q,(q,)))
        if q<u and not q&u and u in valid and compatible(q,u):
            items.append((q|u,(q,u)))
    def join(A,B):
        return all(compatible(i,j) for i in A for j in B)
    def rec(alive,left,seen):
        if left==0:yield tuple(sorted(seen));return
        choices=defaultdict(list)
        for q,u in alive:
            for i in elems(q):choices[i].append((q,u))
        i=min(elems(left),key=lambda j:len(choices[j]))
        for q,u in choices[i]:
            yield from rec([(r,v)for r,v in alive if not r&q and join(u,v)],left^q,seen+u)
    for p in rec(items,(1<<N)-1,()):
        yield p,valid

@lru_cache(None)
def automorphisms(ph,t,R):
    # Include all edge colours and the involution in each directed label.
    n=len(t)
    label=[[ (R[i][j],R[j][i],t[i]==j) for j in range(n)] for i in range(n)]
    col=tuple((int(i==0),ph[i],label[i][i]) for i in range(n))
    while True:
        more=[(c,tuple(sorted((col[j],v) for j,v in enumerate(label[i]))))
              for i,c in enumerate(col)]
        rank={k:i for i,k in enumerate(sorted(set(more)))}
        nxt=tuple(rank[u] for u in more)
        if len(set(nxt))==len(set(col)):break
        col=nxt
    move=set()
    def refine(f,avail):
        if len(f)==n:
            move.update(i for i,j in f.items() if j not in (i,t[i]));return
        best=None
        for u in range(n):
            if u in f:continue
            opts=[v for v in avail if col[u]==col[v] and
                  all(label[u][i]==label[v][j] for i,j in f.items())]
            if not opts:return
            if best is None or len(opts)<len(best[1]):
                best=u,opts
        u,opts=best
        for v in opts:refine({**f,u:v},avail-{v})
    refine({},set(range(n)))
    return frozenset(move)

def graph(P,parts,valid,ph,tau):
    reach={P}
    while True:
        new=reach|{q for q in parts if any(valid[q][elems(j)[0]] for j in reach)}
        if reach==new:break
        reach=new
    nodes=[P]+sorted(reach-{P})
    f=tuple(ph[elems(i)[0]] for i in nodes)
    t=tuple(nodes.index(pair(tau,q)) for q in nodes)
    R=tuple(tuple(valid[q][elems(i)[0]] for q in nodes) for i in nodes)
    return {nodes[i] for i in automorphisms(f,t,R)}

def binary(C,ph,h):
    A=[]
    for i,s in reversed(list(enumerate(ph))):
        if not s:continue
        a=1 if s==1 else -1
        coeff=(a,(-a-3)//2,(-a+3)//2)
        row=[0]*len(C);row[i]=3*h[i]
        for j,v in enumerate(ph):
            if not v:row[j]=-coeff[C[i][j]]*h[j]
        A.append(row)
    equations=[]
    while A:
        # Forward elimination using the last odd pivot, retaining dyadic units.
        r=A.pop()
        assert any(r)
        while all(v%2==0 for v in r):r=[v//2 for v in r]
        p=max(i for i,v in enumerate(r) if v%2)
        equations.append(sum(1<<i for i,v in enumerate(r) if v%2))
        A=[[y*r[p]-w[p]*x for x,y in zip(r,w)] for w in A]
    return equations

def feasible(eq,val1):
    # Binary rows have bit len(C) reserved for the constant term.
    p={}
    for w in eq+[(1<<val1)|(1<<27)]:
        while w:
            i=(w&-w).bit_length()-1
            if i==27:return False
            if i not in p:
                p[i]=w;break
            w^=p[i]
    return True

def dot(r,x):return sum(v*y for v,y in zip(r,x))

def choices(model):
    m,M,H,d,U0,V,e,ad=model
    n=len(m); C,t=U['raw'](m,M,U0,V)
    pt=[i for i,w in enumerate(t) for j in range(w)]
    tau=tuple(j if t[i]==1 else j+1 if j==pt.index(i) else j-1 for j,i in enumerate(pt))
    ph=tuple(0 if i<n else 1 if i<n+len(U0) else 2 for i in pt)
    degrees=[ad[i] for i in pt]; h=[v&-v for v in degrees]
    base=binary(C,ph,h)
    vectors=defaultdict(list)
    for x in product(range(5),repeat=n):
        if not any(v and z for v,z in zip(x,H)):continue
        if any((dot(r,x)-e*v)%5 for r,v in zip(M,x)):continue
        y=x+tuple(dot(r,x)%5 for r,w in U0+V)
        if any(y[i] and (h[j]==32 or ph[j] and tau[j]==j) for j,i in enumerate(pt)):continue
        q=sum(1<<j for j,i in enumerate(pt) if y[i])
        vectors[q].append(x)
    pairs=0;sols=set()
    for parts,valid in covers(C,ph,tau,degrees,h):
        pairs+=1
        equal=base[:]
        for g in parts:
            a,*tail=elems(g)
            equal.extend((1<<a)|(1<<b) for b in tail)
        for P in parts:
            i=elems(P)[0]
            if ph[i] or pair(tau,P)!=P or not any(H[pt[j]] for j in elems(P)):continue
            if any(h[j]!=4 for j in elems(P)):continue
            movable=graph(P,parts,valid,ph,tau)
            I=sorted({pt[j] for j in elems(P)})
            for mask,options in vectors.items():
                if P&mask!=P:continue
                W=[g for g in parts if g!=P and g&mask]
                if any(ph[elems(g)[0]] and pair(tau,g)==g for g in W):continue
                need=[g for g in W if min(h[j] for j in elems(g))==4]
                J=[g for g in need if not ph[elems(g)[0]]]
                eq=equal+[(1<<elems(g)[0])^(1<<tau[elems(g)[0]]) for g in J]
                if not feasible(eq,i) or any(not feasible(eq+[1<<elems(g)[0]],i)for g in need):continue
                reach={P}
                while True:
                    old=len(reach)
                    reach |= {g for g in parts if any(valid[g][elems(j)[0]]for j in reach)}
                    if old==len(reach):break
                if any(g in reach-movable for g in J):continue
                for x in options:
                    k=[next(b for b in (-3,-1,1,3) if (4*b-x[j])%5==0) for j in I]
                    if k[0]<0 or sum(m[i]*v*v for i,v in zip(I,k))>35:continue
                    sols.add((P,parts,x))
    return pairs,sols

if __name__=="__main__":
    total=0
    for i,c in enumerate(U['models']()):
        pairs,ans=choices(c)
        ref={(s[4],tuple(sorted(s[3])),s[2]) for s in U['local_choices'](c)}
        print(i+1,pairs,len(ans),len(ref),len(ans^ref),flush=True)
        assert ans==ref
        total+=len(ans)
    assert total==928
    print('All 928 choices agree as sets.')
