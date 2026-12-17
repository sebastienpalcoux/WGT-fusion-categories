"""Log effectful changes to preliminary exponents and digit bounds.

Use the same source as the delivered census. Intercept its tuple changes
and independently check the support, target and effect against the relevant
result. Count visits, including any cases later pruned. Indexing is from zero.
"""
from collections import Counter
from hashlib import sha256
from math import prod
from pathlib import Path
import ast
import sys

assert __debug__ and len(sys.argv)==2
path=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(path))
import census
assert census.RANK==77
stats=Counter()

def check(n,name,before,after,env):
    if before==after:return
    line=n
    n-=31
    S,m,J,P=map(env.get,('s','m','J','sparse'))
    Q=set(J)
    k=len(S)
    assert len(before)==len(after)==2*k+1
    changed=[i for i,(x,y) in enumerate(zip(before,after)) if x!=y]
    assert all(before[i]<after[i] for i in changed)
    digits=[i-k for i in changed if i>=k]
    assert len(digits)<=1 and (not digits or len(changed)==1)
    p=0
    if digits:
        p=S[digits[0]]
        assert p in P and after[changed[0]]==(3 if n==978 and p==7 else 2)
    U=(2,3,5,7)
    if n==790:
        assert p==11 and S[1]==3 and set(S[2:])==Q|{11}
        assert any(c%prod(Q)==0 for c in (35,65,95))
        ref='parityX'
    elif n==794:
        assert m==6 and S==U
        ref='single7paired'
    elif n==797:
        assert p==5 and m==6 and S==U+(13,) and Q=={7,13}
        ref='pair-thirteen'
    elif n==799:
        assert p==13 and m and S==U+(13,) and J=={5:1,7:2}
        ref='single13small'
    elif n==801:
        assert p==7 and m in (3,4) and S==U+(13,) and J=={5:1,13:1}
        ref='seven-thirteen-three' if m==3 else 'sparse7four'
    elif n in (804,807,810):
        assert p in (11,13) and m in (3,4) and S==U+(11,13)
        assert Q=={5,7,143//p} and J[5]==J[143//p]==1 and J[7] in (1,2)
        ref='three-sparse' if m==3 else 'sparse11four'
    elif n==813:
        assert p==5 and m==6 and S==U+(11,13) and J=={7:2,11:1,13:1}
        ref='largeshift'
    elif n in (818,820,858):
        assert m==6 and set(S)=={2,3,p}|Q
        assert (Q=={5,11,13} and p==7 or
                len(Q)==2 and min(Q)==5 and max(Q) in (11,13,17,19) and p>=11 or
                Q in [{5,7,q} for q in (11,13,17,19)]
                  and (p*p>=70*max(Q) or 11<=p<=31 and p**3>=70*max(Q)))
        ref='free-single'
    elif n==829:
        assert p==5 and m and S==U and J=={7:1}
        ref='single-five-seven'
    elif n==832:
        assert m and S[:2]==(2,3) and k==4 and S[2] in (5,7) and Q=={S[2]}
        assert S[3]==p and p in (11,13,17,19,23,29,31)
        ref='single-pq'
    elif n in (837,842):
        assert m>=3 and set(S)=={2,3,p}|Q
        assert (len(Q)==1 and 2*min(Q)<=p*p or
                Q=={5,7} and (p in (11,13,17,19,23,29,31) or m==6))
        ref='sparse-long' if k==4 or p in (11,13,17,19,23,29,31) else 'sparse-cost'
    elif n==850:
        assert m==6 and set(S)=={2,3,p}|Q
        assert (p==7 and Q in [{5,q} for q in (11,13,17,19)] or
                p in (11,13) and Q=={5,7,143//p})
        ref='single-app'
    elif n==866:
        assert m==6 and S==U and J=={7:1}
        assert set(changed)<={1,2} and after[1:3]==(max(5,before[1]),max(4,before[2]))
        ref='seven-profile'
    elif n==962:
        assert p==7 and m>=3 and S==U+(11,) and J=={5:1,11:2}
        ref='seven-eleven-double'
    elif n==967:
        assert m==8
        ref='eights78'
    elif n==978:
        assert S==U+(11,) and Q|P=={5,7,11} and J.get(11,1)==1
        ref='symbol-5711'
    elif n==986:
        assert S in (U+(11,13),U+(11,17)) and m==6
        assert p in (11,S[5]) and J[5]==1 and J[7] in (1,2)
        if S[5]==17:
            assert J[7]==2
            ref='two-seventeen'
        else:
            ref='two-eleven' if J[7]==2 else 'joint1113'
    elif n==993:
        assert S==U+(13,) and J=={5:1} and p in (7,13) and m==6
        ref='joint713'
    elif n in (1001,1003):
        assert S==U+(13,) and m==2 and J=={5:1,7:1}
        if p:assert p==13
        else:assert changed==[0] and after[0]==12
        ref='single13one'
    elif n in (1008,1010):
        assert S==U+(11,13) and m==6 and J=={7:1,11:1,13:1}
        if p:assert p==5
        else:
            assert set(changed)<={0,1} and after[:2]==(max(before[0],5),max(before[1],55))
        ref='three71113'
    else:
        raise ValueError((n,before,after))
    stats[line,m,k,name,p or '-',','.join(map(str,changed)),'sq:'+ref]+=1

class Changes(ast.NodeTransformer):
    def visit_Assign(self,u):
        found=[x for x in ast.walk(u.targets[0]) if isinstance(x,ast.Subscript)
               and isinstance(x.value,ast.Name) and x.value.id in ('tail','copy')]
        if not found:return u
        t=found[0].value.id
        a,b=ast.parse(f'_prior=tuple({t}); _check({u.lineno},"{t}",_prior,tuple({t}),locals())').body
        return [ast.copy_location(a,u),u,ast.copy_location(b,u)]

source=(path/'census.py').read_text()
func=next(t for t in ast.parse(source).body if isinstance(t,ast.FunctionDef) and t.name=='profiles')
func=Changes().visit(func)
module=ast.fix_missing_locations(ast.Module(body=[func],type_ignores=[]))
ns=vars(census).copy()
ns['_check']=check
exec(compile(module,'<audit>','exec'),ns)
rows=[x for x in ns['profiles']() if census.pure_bound(x)]
assert sha256(''.join(f'{i} {x}\n' for i,x in enumerate(rows)).encode()).hexdigest()=='8e416ee93372831cd4b528c91f5d482b93b38f2925d4669ecddcfcde682d0233'
print('source_line','m','k','target','digit_prime','columns','manuscript_label','visits',sep='\t')
for key,n in sorted(stats.items()):
    print(*key,n,sep='\t')
