"""Check direct theorem hypotheses and reconstruct every refinement from decoded tables.

Run as python3 partition78.py verification/rank verification/audit [output.tsv].
No call to the profile partition or its search driver is used.
"""
import csv,sys
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product
assert __debug__ and len(sys.argv) in (3,4)
root,folder=map(Path,sys.argv[1:3])
sys.path.insert(0,str(root.resolve()))
import release,six77,allpacket77

def read(name):
    with (folder/(name+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def vec(s):
    return tuple(map(int,s.split(','))) if s!='-' else ()
profiles=read('profiles')
jobs=read('recursive')
assert len(profiles)==3573
by_parent=defaultdict(list)
for job in jobs:
    p=int(job['preliminary'])
    assert p in range(len(profiles))
    by_parent[p].append(job)
direct=Counter()
changes=Counter()
counts=Counter()
from fractions import Fraction as F
from functools import lru_cache
from math import prod
from itertools import combinations_with_replacement
import powers78,means78
def cost(b):return F(1,64)-F(1,b*b)
def possible_digit(p,digits):
    assert m==4 and k>=5 and E<={6} and p in P
    allowance=F(1,10**8)+F(1,4)+F(72,64)-1-3*cost(20)
    allowance-=sum(j*(F(q,64)-F(1,q)) for q,j in c.items())
    if a>=17 or b>=11:allowance-=F(1,64)-F(2,729**2)
    for q in P-{p}:
        allowance-=((q-1)*digits[S.index(q)]+1)*cost(q*q)
    return min(p-1,int((allowance//cost(p*p)-1)//(p-1)))

def covered():
    if theorem=='eights78':return m==8
    if theorem=='three5':return k>=4 and m==3 and a>=4
    if theorem=='joined77none':return S==(2,3,7,11) and set(c)=={7,11}
    if theorem=='quad78pair':return m==4 and S==(2,5,7,11) and c=={7:1,11:1} and 10 in E
    if theorem=='packet71176':return m==6 and k==4 and set(c)&{7,11}
    if theorem=='twins76':return m==6 and k==4 and len(c)>=2 and sum(S[1:])<=69
    if S[:2]!=(2,3):return False
    assert min(a,b)>=2
    if theorem=='qmom77':
        return H[:2]==(5,7) and k==5 and set(c)==set(H) and (
            H[2]==13 or (H[2] in (17,19) and set(c.values())=={1}))
    if theorem=='midmom77':return H==(5,11,13) and c=={5:1,11:1,13:1}
    if theorem=='four78':return H==(5,7,11,13) and c=={5:1,7:1,11:1,13:1}
    if theorem=='eleven78':return H==(5,7,11) and c=={5:1,7:1,11:2}
    if theorem=='threeq78':return k==5 and c in ({5:1,11:1,13:2},{5:1,11:1,19:1},{5:1,13:1,17:1})
    if theorem=='double71377':
        return H==(5,7,13) and c=={5:1,7:2} and P=={13} or (
            H==(5,7,11,13) and c=={5:1,7:2,11:1} and P=={13} and m<=2)
    if theorem=='h7q78':
        return H==(5,7,11,17) and c=={5:1,7:2,11:1,17:1} or (
              P=={11} and (H==(5,7,11) and c=={5:1,7:2} or
              H==(5,7,11,13) and c=={5:1,7:2,13:1}))
    if theorem=='mixtriple77':
        return H[:2]==(5,7) and H[2:] in ((11,),(13,),(17,),(11,13)) and j==2 and set(H[2:])<=set(c)
    if theorem=='single78':
        return m in (1,2) and H[:2]==(5,7) and k==5 and (
               P=={H[2]} and c=={5:1,7:j} and
               (j==1 and H[2]==13 or j in (1,2) and H[2] in (17,19)))
    if theorem=='mixedsmall78':return H==(5,7) and m<=3 and j==1 and 10 in E
    if theorem=='smallm78':
        return H==(5,7) and m<=3 and j==1 and P=={5} and (
            h[2]>(1 if a>=17 or b>=8 else 2,2,2 if b>=8 else 3,3)[m])
    if theorem=='mix72578':return H==(5,7) and c=={5:1} and A=={14} and m==2
    if theorem=='mix51178':return H==(5,11) and c=={11:1} and 10 in E and m==3
    if theorem=='jointlow78':return H==(5,7,13) and m==3 and E=={6} and c=={7:1,13:1} and P=={5}
    if theorem=='mixthree78':
        return H in ((5,7,11),(5,7,13)) and m in (2,3) and (
           A=={10} and c=={7:1,H[2]:1} or m==3 and H[2]==11 and (
             A=={10} and c=={7:2} and P=={11} or
             A=={10,15} and c=={7:1,11:1} or
             E=={6,14} and c=={5:1,11:1}))
    if m==4:
        if theorem=='iso77':return H in ((5,11),(5,13)) and a>2 and len(P)==len(c)==1 and set(c.values())=={1}
        if theorem=='quad78large':return H in ((5,11),(5,13)) and c=={H[1]:1} and 10 in E
        if theorem=='quad78sparse':return H==(5,7) and P=={7} and 10 in E
        if theorem=='quad78mix':return H==(5,7) and j==1 and 10 in E
        if theorem=='quad78seven':return H==(5,7) and A=={14} and c=={5:1}
        if theorem=='quad78-triple':return H==(5,7) and A=={30} and j==1
        if theorem=='sign7q78':return H==(7,11,13) and c=={7:1,11:1,13:1}
        if theorem=='five1117':return H==(5,11,17) and c=={5:1,11:1,17:1}
        if theorem=='digit478':return not A and any(h[S.index(p)]>possible_digit(p,h) for p in P)
        if theorem=='singleshort478':return not A and (
             H==(5,11,13) and c=={5:1,11:1} and P=={13} and possible_digit(13,h)==1 or
             H==(5,7,11,17) and c=={5:1,7:2,11:1} and P=={17} and possible_digit(17,h)==1)
        if theorem=='power478':return H==(5,7,13,17) and not A and c=={5:1,7:2,13:1} and P=={17} and possible_digit(17,h)==1
        if theorem=='mixdouble78':return H==(5,7,11) and j in (1,2) and (
                A=={10} and c.get(11)==2 or A=={10,15} and c.get(11)==1)
        if theorem=='mixseven78':return H in ((5,7,11),(5,7,13)) and A=={14} and c=={5:1,H[2]:1}
        if theorem=='mixsparse78':return H in ((5,7,11),(5,7,13)) and A=={10} and j in (1,2) and P=={H[2]}
        if theorem=='mix71378':return H==(5,7,13) and A=={10} and c=={7:1,13:1}
        if theorem=='mix71178':return H==(5,7,11) and A=={10} and c=={7:1,11:1}
        if theorem=='mixmore78':return H in ((5,7,17),(5,7,11,13)) and A=={10} and c=={p:1 for p in H[1:]}
    if m==6:
        if theorem=='allpacket77':return any(H==L and c==dict(zip(L,J)) for L,J,n in allpacket77.cases())
        if theorem=='fusion713':return H==(5,7,13) and 7 in c and 13 in c
        if theorem=='fusion717':return H==(5,7,17) and j in (1,2) and c.get(17)==1
        if theorem=='fusion71923':return H in ((5,7,19),(5,7,23)) and j in (1,2) and c.get(H[2])==1
        if theorem=='fusion57q':return H in ((5,7,11),(5,7,13)) and c.get(5)==1 and H[2] in c
        if theorem=='q23double76':return H==(5,7,11,23) and c=={5:1,7:2,11:1,23:1}
        if theorem=='packet1378':return H==(5,13) and c.get(13)==1
        if theorem=='four6r78':
            return k==4 and ((P=={7,11} and not A) or (
                  H[0]==5 and A=={10} and lo[2]>=2 and (P=={11} or P=={7} and h[3]>=2)))
        if theorem=='mix7s78':return H in ((5,7,11),(5,7,13)) and c=={5:1} and A=={14} and P=={H[2]}
        if theorem=='mix7111378':return H==(5,7,11,13) and c=={5:1,11:1,13:1} and A=={14}
        if theorem=='mix6r78':
            return dense==1 and H[0]==5 and 10 in A and A<={10,15} and (
             P=={7} and c in ({11:1},{13:1}) or
             not P and c in ({11:1,13:1},{7:1,11:1,13:1},{7:2,11:1,13:1}) or
             P=={13} and c in ({7:1,11:1},{7:2,11:1}) or P in ({11},{13},{17}) and c in ({7:1},{7:2}))
        if theorem in ('sparsesix78','sixpairs78'):
            if E!={6} or dense!=1:return False
            return any(J==c and ({p,q}-{0})==P and h[S.index(p)]>=f and (
                (theorem=='sparsesix78' and D==0) or
                (theorem=='sixpairs78' and D==1 and J=={5:1} and P in ({7,17},{11,13})))
              for p,q,J,f,D,U,V in six77.entries())
    return False

@lru_cache(None)
def finite(J,Q):
    """Independent direct table of all exact children below 40 or 26.
    Q contains the sparse prime, digit range and first omitted valuation.
    """
    primes=dict(J)
    out=set()
    for powers in product(*(range(3,n,2) for p,f,t,n in Q)):
        U=[p**v for (p,*_),v in zip(Q,powers)]
        W=prod(U)*prod(primes)
        q=min(primes)
        assert q in (5,7)
        assert (W*max(2**39,3**25))**(q-2)<2**800
        # Compute admissible residues of the signed common complement
        # modulo the full odd product away from three.
        options=[]
        for (p,f,t,n),gamma in zip(Q,powers):
            ds=[p**i for i in range(0,gamma-2,2)]
            options.append({1+sum(row) for h in range(f,t+1)
                            for row in combinations_with_replacement(ds,h-1)})
        targets=set()
        for C in product(*options):
            D=sum((W//p)*j for p,j in J)+sum((W//u)*d for u,d in zip(U,C))
            for eps in (1,-1):
                targets.add((eps*pow(D,-1,W))%W)
        residues=defaultdict(list)
        for b0 in range(2,800):residues[pow(3,b0,W)].append(b0)
        for a0 in range(2,800):
            for t in targets:
                z=t*pow(2,-a0,W)%W
                for b0 in residues.get(z,[]):
                    if a0>=40 and b0>=26:continue
                    M=W*2**a0*3**b0
                    if all((j*M//p//X)**((p-1)//j-1)>X*p**((p-1)//j-1)
                           for p,j in J for X in (2**a0,3**b0,*U)):
                        out.add((a0,b0,*powers))
    return out

def refined():
    assert not exact and E<={6} and dense==1
    def child(u=2,v=2,dig=None,**kwargs):
        return (tuple(max(t, (u,v)[i] if i<2 else kwargs.get('more',{}).get(S[i],1))
                      for i,t in enumerate(lo)),dig or h,0)
    def both(U,V):
        return [(a,b)] if (a>=U or b>=V) else [(U,b),(a,V)]
    if S==(2,3,5,7) and c=={7:1} and m<=3:
        assert P=={5}
        if m==3:return 'height78',[((3,15,3,1),(1,1,3,1),1)]
        if m==2 and a>=17:return 'height78',[child(a,9)]
        assert b>=11 and a<9
        return 'height78',[child(9,b)]
    if m<=3:
        assert E=={6}
        if m==0 and H==(5,7,13) and c=={5:1,7:1} and P=={13}:
            return 'jointlow78',[child(120,82)]
        if m==2 and H==(5,7,13) and c=={5:1,13:1} and P=={7}:
            return 'jointlow78',[child(118,20)]
        assert m==2 and H==(5,7,11,13) and c=={5:1,7:1,11:1} and P=={13}
        return 'jointlow78',[child(120,120)]
    if m==4 and k==4:
        assert E=={6}
        if H==(5,7) and P=={5,7}:
            return 'quad78crt',[child(u,v,(1,1,g,d)) for g,d in ((1,1),(2,1),(1,2))
                   for u,v in ((44,2),(2,80)) if d!=g or u==2]
        assert a==2 and b>=11 and len(P)==1 and set(c.values())=={1}
        V={(5,7):128,(5,11):36,(11,5):48}[next(iter(P)),next(iter(c))]
        return 'quad78crt',[child(2,V)]
    if m==6:
        assert a>=3 and b>=2
        if k==4:
            assert P in ({5,11},{5,13}) and h[2:]==(1,1)
            return 'four6r78',[child(i,j) for i,j in both(112,112)]
        if k==5 and (P=={5,7} and c=={13:1} or P=={5,17} and j in (1,2)):
            assert h[2]==1
            return 'extsix78',[child(i,z) for i,z in both(112,112)]
        if P=={5,13} and c=={7:j}:
            assert j in (1,2)
            # Exceptional paired digit needs the two higher valuations.
            out=[]
            for u,v in both(112,112):
                for d in (1,2):
                    if d==1 and j==1 and E:continue
                    dig=(*h[:2],d,*h[3:])
                    new={5:9,13:7} if (d,j)==(1,2) else {}
                    out.append(child(max(u,4),v,dig,more=new))
            return 'sixpairs78' if j==1 and E else 'sparsesix78',out
        assert E=={6}
        if c=={7:1,11:1,13:1} and P=={5} and b>=55:
            return 'power6x78',[child(65,b)]
        for p,q,J,f,D,U,V in six77.entries():
            if D and c==J and P=={p,q}-{0} and h[S.index(p)]==f:
                assert not q or h[S.index(q)]==1
                return 'sparsesix78',[child(i,z) for i,z in both(U,V)]
        raise ValueError((n,S,E,P,c))
    assert m==4 and k>=5
    packet=tuple(sorted(c.items()))
    cuts=(*release.CUTS,(5,11,{7:2},2,3,120,120),
         (5,13,{7:1},1,2,120,120),(13,0,{5:1,7:1},2,2,120,120),
         (7,17,{5:1},1,1,120,120))
    tails=[(a,b)]
    split=None
    if c=={5:1} and P=={7,13}:split=7
    if E:
        if c=={7:1,13:1} and P=={5}:split=5
        if c in ({5:1,17:1},{5:1,11:1,13:1}) and P=={7}:split=7
    if E or split==7 and P=={7,13}:
        for p,q,J,f,D,U,V in cuts:
            if c==J and P=={p,q}-{0} and h[S.index(p)]>=f:
                assert possible_digit(p,h)<=D and (not q or possible_digit(q,h)<=1)
                tails=both(U,V)
                break
    digits=[h]
    if split:
        i=S.index(split)
        if h[i]==1:digits.append((*h[:i],2,*h[i+1:]))
    out=[]
    for (u,v),d in product(tails,digits):
        if not E or not c:
            out.append(child(u,v,d))
            continue
        if P in ({7,13},{11,13}) and c in ({5:1},{5:1,7:1},{5:1,7:2}) and (7 not in P or d[3]==1):
            out.extend((child(max(u,60),max(v,38),d),
                        child(u,v,d,more={x:{7:21,11:17,13:15}[x] for x in P})))
            continue
        Q=()
        more=[]
        if len(P)==1 and max(c.values())<=2:
            p=next(iter(P))
            f=d[S.index(p)]
            D=1 if f==1 and split==p else possible_digit(p,d)
            for z,K,N in powers78.cases:
                if z==p and prod(c)==K and 1<=D<=(3 if K==91 else 4):
                    Q=((p,f,D,N),)
        if P=={5,13} and c=={7:2}:
            assert possible_digit(5,d)<=3 and possible_digit(13,d)==1
            Q=((5,d[2],3,9),(13,1,1,7))
            more=[child(u,v,d,more={5:9}),child(u,v,d,more={13:7})]
        if not Q:
            out.append(child(u,v,d))
            continue
        out.append(child(max(u,40),max(v,26),d))
        out.extend(more)
        for i,z,*g in finite(packet,Q):
            if i<u or z<v:continue
            sparse={p:e for (p,*_),e in zip(Q,g)}
            if any(e<lo[S.index(p)] for p,e in sparse.items()):continue
            if any(P=={p} and c=={q:1,r:1} and g==[3] and (i,z) in solutions
                   for p,q,r,solutions in means78.cases):continue
            out.append(((i,z,*(sparse.get(p,1) for p in H)),d,1))
    return 'four-sparse',out

changed_rows=[]
references={
  'height78':'sq:smallm78,sq:height78',
  'jointlow78':'sq:lowcrt78,sq:jointlow78',
  'quad78crt':'sq:quad78crt',
  'four-sparse':'sq:digit478,sq:power478,sq:project78,sq:doublebig78',
  'four6r78':'sq:four6r78',
  'extsix78':'sq:sparsesix78,sq:mix7111378',
  'power6x78':'sq:power6x78',
  'sixpairs78':'sq:sparsesix78,sq:sixpairs78',
  'sparsesix78':'sq:sparsesix78',
}
for n,u in enumerate(profiles):
    assert int(u['id'])==n
    S=vec(u['S'])
    H=S[2:]
    k,m=len(S),int(u['m'])
    E=set(vec(u['edge_products']))
    A=E-{6}
    dense=int(u['dense_product'])
    c={p:j for p,j in zip(S,vec(u['j'])) if j}
    j=c.get(7,0)
    P={p for p in S if p>3 and p not in c and all(x%p for x in (dense,*E))}
    lo,h=map(vec,(u['exponents'],u['digits']))
    a,b=lo[:2]
    exact=int(u['exact_flag'])
    if u['exclusion']!='recursion':
        theorem=u['exclusion'].removeprefix('sq:')
        assert covered() and n not in by_parent,(n,theorem)
        direct[theorem]+=1
        continue
    children=by_parent[n]
    assert children and all(int(v['children'])==len(children) for v in children)
    actual=sorted((vec(v['exponents']),vec(v['digits']),int(v['exact_flag'])) for v in children)
    if actual==[(lo,h,exact)]:
        assert children[0]['refined']=='0'
    else:
        theorem,expected=refined()
        assert actual==sorted(set(expected)),(n,actual,expected)
        counts[len(children)]+=1
        changes[theorem]+=1
        changed_rows.append((n,m,u['S'],u['j'],u['digits'],u['exponents'],
                             theorem,references[theorem],len(children),
                             ','.join(v['job'] for v in children)))
if len(sys.argv)==4:
    with Path(sys.argv[3]).open('x') as dest:
        tsv=csv.writer(dest,delimiter='\t',lineterminator='\n')
        tsv.writerow(('parent','m','support','packet_indices','initial_digits','initial_exponents',
                      'family','references_for_family','child_count','jobs'))
        tsv.writerows(changed_rows)
print('Direct rows',sum(direct.values()),len(direct),'theorems')
for name,total in sorted(direct.items()):print(name,total)
print('Recursion',len(by_parent),'parents',len(jobs),'assignments',len({int(v['job']) for v in jobs}),'jobs')
print('Changed ranges',sorted(changes.items()),'children per modified profile',sorted(counts.items()))
print('Every listed profile matches a theorem or a covering family of children.')
