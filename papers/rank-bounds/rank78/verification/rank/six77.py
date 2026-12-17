"""m=6 profile rules for actual rank 76. Stable keys do not depend on census order."""
from fractions import Fraction as F
from sparse76 import few
from mixed6r77 import c, raw, initial

# Column order is (p, q, J, f, A, alpha_cutoff, beta_cutoff).
# Zero for q means only one sparse prime. Zero for A excludes immediately.
# By default the two cutoffs are 112.
def entries():
    for j in (1,2):
        yield 5,11,{7:j},2,3,112,112
        yield 5,13,{7:j},1,2,112,112
        yield 11,0,{7:j,13:1},1,1,112,112
        yield 5,0,{7:j,11:1,13:1},2,2,112,112
        yield 11,0,{5:1,7:j,13:1},2,2,112,112
        for p,q in ((11,17),(11,19),(13,17)):
            yield p,q,{5:1,7:j},1,1,112,112
    yield 7,0,{5:1,11:1},3,3,112,112
    yield 7,0,{5:1,11:2},2,2,58,36
    yield 7,13,{5:1},2,2,112,112
    yield 7,17,{5:1},1,1,112,112
    yield 7,19,{5:1},1,1,112,112
    yield 11,13,{5:1},1,1,112,112
    yield 5,13,{7:1,11:1},1,0,112,112
    yield 5,11,{7:2,13:1},1,0,112,112
    yield 5,13,{7:2,11:1},1,1,112,112
    yield 5,0,{7:1,11:1,13:1},1,2,65,112
    yield 7,11,{5:1,13:1},1,1,112,112
    yield 7,13,{5:1,11:1},1,1,112,112
    yield 7,0,{5:1,11:1,13:1},2,2,112,112
    yield 7,0,{5:1,11:1,17:1},1,1,112,112


def entry(x):
    if (x.m!=6 or x.S[:2]!=(2,3) or x.edges!={6} or
        x.dense!=1 or x.exact or min(x.low[0]-3,x.low[1]-2)<0):
        return
    for row in entries():
        p,q,J,f,A,a,b=row
        if J!=x.J or x.sparse!=({p,q} if q else {p}):continue
        if x.digit[x.S.index(p)]!=f or (q and x.digit[x.S.index(q)]!=1):continue
        return row


def high_excluded(p,q,J):
    return ((p,q,J)==(5,13,{7:2,11:1}) or
            (p,q) in ((11,19),(13,17)) and J=={5:1,7:1})


def exclusion(x):
    if x.m!=6 or x.S[:2]!=(2,3) or x.dense!=1:return
    S,J,P=x.S,x.J,x.sparse
    if S==(2,3,5,7,11,23) and J=={5:1,7:2,11:1,23:1}:return 'q23double76'
    if len(S)==4:
        if P in ({5,13},{7,11}) and x.edges=={6}:return 'four6r77'
        if (S[2]==5 and x.low[2]>=2 and 10 in x.edges and x.edges<={6,10}
            and (P=={11} or J=={13:1})):return 'four6r77'
        return
    if 14 in x.edges and x.edges<={6,14} and S[:4]==(2,3,5,7) and len(S)==5:
        if ((P=={11} and J=={5:1}) or
            J in ({5:1,11:1},{5:1,11:2},{5:1,13:1})):return 'mix7r77'
    if 10 in x.edges and x.edges<={6,10,15} and S[2]==5:
        if (P=={7} and J=={11:1} or
            not P and J in ({7:1,19:1},{7:2,19:1},{11:1,13:1},
                             {7:1,11:1,13:1},{7:2,11:1,13:1}) or
            P=={13} and J=={7:1,11:1} or
            P in ({11},{13},{17}) and J in ({7:1},{7:2})):return 'mix5r77'
    row=entry(x)
    if row:
        p,q,J,f,A,_,_=row
        if not A or high_excluded(p,q,J):return 'sparsesix77'


def split(x):
    if x.m!=6 or x.edges!={6} or x.dense!=1 or x.exact:return
    if x.S==(2,3,5,11) and x.sparse=={5,11}:
        a=b=112
        assert x.digit[2:4]==(1,1)
    else:
        row=entry(x)
        if not row:return
        p,q,J,f,A,a,b=row
        assert A and not high_excluded(p,q,J)
    pair=x.S==(2,3,5,7,13) and x.sparse=={5,13}
    out=[]
    for u,v in ((a,2),(3,b)):
        if (u==3 and x.low[0]>=a) or (v==2 and x.low[1]>=b):continue
        out.append((u,v))
    if not out:out=[(3,2)]
    children=[]
    for u,v in out:
        for digit in ((1,2) if pair else (None,)):
            r=list(x.row)
            i=x.start
            r[i]=max(r[i],u,4 if pair else 3)
            r[i+1]=max(r[i+1],v)
            if pair:
                r[i+len(x.S)+2]=digit
                if x.J=={7:2} and digit==1:
                    r[i+2]=max(r[i+2],9)
                    r[i+4]=max(r[i+4],7)
            children.append(tuple(r))
    return tuple(dict.fromkeys(children))


def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    for p,q,J,f,A,a,b in entries():
        n=1+int(q>0)+sum(h%2 for h in J.values())
        B=initial(J,n)-2*c(9)
        Q=q*c(q*q) if q else 0
        assert B<((A+1)*(p-1)+1)*c(p*p)+Q
        if q:assert B<((p-1)*f+1)*c(p*p)+(2*q-1)*c(q*q)
        print('Sparse',p,q,J,(f,A),(a,b),end=' ')
        if not A:
            print('impossible')
            continue
        for z in ([q] if q else [])+[p]:
            other=Q if z==p else ((p-1)*f+1)*c(p*p)
            # Bound pure counts without including residual-position charges.
            assert raw(J)-F(8999,100000)-other<(z*z-2)*c(z*z)
        hits=list(few(p,A,f,q or None,J,high=(a,b)))
        if (p,q,J)==(7,0,{5:1,11:1}):
            assert len(hits)==3 and all(t[3:]==(2,(3,),None) for t in hits)
        else:
            assert not hits,(p,q,J,hits)
        print('low exponent candidates',len(hits))
        if high_excluded(p,q,J) or (p,q,J)==(5,11,{7:1}):
            D=2*c(42) if J.get(7)==2 else 0
            T=raw(J)-D-min(F(11091,100000)+(n-1)*c(20),F(12653,100000)+(n-2)*c(20))
            minimum=3 if (p,q,J)==(5,11,{7:1}) else 1
            assert T<((p-1)*minimum+1)*c(p*p)+Q
    print('All m=6 sparse cutoffs verified.')


if __name__=='__main__':verify()
