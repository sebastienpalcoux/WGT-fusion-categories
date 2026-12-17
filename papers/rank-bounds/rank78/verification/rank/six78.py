"""Six fours at actual rank 77, sparse bounds and rank-free dispatch."""
from fractions import Fraction as F
from sparse76 import few
from mixed6r77 import c, raw, initial, H, v, L5, w
import allpacket77
import six77
import mix6r78
import extsix78


def exclusion(x):
    m,S,J,P,E=x.m,x.S,x.J,x.sparse,x.edges
    if m!=6:return
    if mix6r78.applies(x):return "mix6r78"
    if (why:=extsix78.exclusion(x)):return why
    if S==(2,3,5,7,11,23) and J=={5:1,7:2,11:1,23:1}:return 'q23double76'
    if S==(2,3,5,7,13) and J.get(7) and J.get(13):return 'fusion713'
    if S[:4]==(2,3,5,7) and S[4:] in ((11,),(13,)) and J.get(5)==1 and S[-1] in J:return "fusion57q"
    if S[:4]==(2,3,5,7) and S[4:] in ((11,),(13,)) and J=={5:1} and P=={S[-1]} and x.neighbours(7)=={2}:return "mix7s78"
    if len(S)==5 and S[:4]==(2,3,5,7) and J.get(7) in (1,2) and J.get(S[-1])==1:
        if S[-1]==17:return "fusion717"
        if S[-1] in (19,23):return "fusion71923"
    if len(S)==4 and {7,11}&J.keys():return 'packet71176'
    if len(S)==4 and len(J)>=2 and sum(S[1:])<=69:return 'twins76'
    if S==(2,3,5,13) and J.get(13)==1:return 'packet1378'
    if S==(2,3,5,7,13) and J=={5:1,7:2} and P=={13}:return 'double71377'
    if S in ((2,3,5,7,17),(2,3,5,7,19)) and J=={5:1,7:1,S[-1]:1}:return 'qmom77'
    if S==(2,3,5,11,13) and J=={5:1,11:1,13:1}:return 'midmom77'
    if allpacket77.applies(x):return 'allpacket77'
    if S[:2]!=(2,3) or x.dense!=1:return
    if len(S)==4:
        if P=={7,11} and E<={6}:return 'four6r78'
        if 10 in E and E<={6,10} and S[2]==5 and x.low[2]>=2:
            if P=={11} or (P=={7} and x.digit[3]>=2):return 'four6r78'
    row=six77.entry(x)
    if row and not row[4]:return 'sparsesix78'
    if row and len(S)==5 and J=={5:1} and P in ({7,17},{11,13}):return 'sixpairs78'


def split(x):
    if (part:=extsix78.split(x)):return part
    if x.m!=6 or x.S[:2]!=(2,3) or x.dense!=1 or x.exact or not x.edges<={6}:return
    if len(x.S)==4 and x.sparse in ({5,11},{5,13}):
        a=b=112
        assert x.digit[2:]==(1,1)
    else:
        row=six77.entry(x)
        if not row:return
        p,q,J,f,A,a,b=row
        if not A:return
        if (p,q,J)==(5,13,{7:1}):
            # The digit-one case is impossible by sq:sixpairs78.
            return tuple(r for r in six77.split(x) if r[x.start+len(x.S)+2]==2)
        if (p,q,J)==(5,0,{7:1,11:1,13:1}) and x.low[1]>=55:
            # sq:power6x78, including the possible (65,55,3) branch.
            if x.low[0]>=65:return
            return ((*x.row[:x.start],65,*x.row[x.start+1:]),)
        if not six77.high_excluded(p,q,J):return six77.split(x)
    if x.low[0]>=a or x.low[1]>=b:return
    return tuple((*x.row[:x.start],max(x.low[0],u),max(x.low[1],v0),
                  *x.row[x.start+2:]) for u,v0 in ((a,2),(3,b)))


def four():
    R=raw({})+w
    for p,q,B in ((5,11,3),(5,13,2),(7,11,1)):
        G=2*(c(72)+c(8*p**3)+c(8*q**3))-v
        T=R-G-2*c(9)
        assert G<7*c(72)
        assert T<p*c(p*p)+(2*q-1)*c(q*q)
        assert T<((p-1)*(B+1)+1)*c(p*p)+q*c(q*q)
        assert T<(p*p-2)*c(p*p)+q*c(q*q)
        assert T<p*c(p*p)+(q*q-2)*c(q*q)
        print('Four sparse primes',p,q,B)
        if p==5:
            assert not list(few(p,B,2,q,{},high=(112,112)))
            assert R<F(11091,10**5)+c(25)+13*c(25)+q*c(q*q)
    for q,z in ((7,13),(11,11)):
        G=2*(c(72)+c(200)+c(8*q**3))-v
        E=R-G-L5-z*c(q*q)
        assert G<7*c(72)
        assert E<F(3814,10**5)
        assert 3*c(9)>c(12)
        assert E-c(12)<min(F(3516,10**5),3*c(10)+c(20))
        assert E<min(4*c(40),c(30)+2*c(60),2*c(10)+c(40)+c(80))
        if q==7:assert E<2*c(10)+c(20)
        print('Four mixed five, q',q,'E',E)


def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    four()
    for p,q,J,f,A,a,b in six77.entries():
        n=1+int(q>0)+sum(h%2 for h in J.values())
        B=initial(J,n)+w-2*c(9)
        Q=q*c(q*q) if q else 0
        # For the first pass use one extra unit where necessary.
        A0=A+int(B>=((A+1)*(p-1)+1)*c(p*p)+Q)
        assert B<((A0+1)*(p-1)+1)*c(p*p)+Q
        if q:assert B<((p-1)*f+1)*c(p*p)+(2*q-1)*c(q*q)
        for z in ([q] if q else [])+[p]:
            other=Q if z==p else ((p-1)*f+1)*c(p*p)
            assert raw(J)+w-H-other<(z*z-2)*c(z*z)
        assert A0>=f
        hits=list(few(p,A0,f,q or None,J,high=(a,b)))
        if (p,q,J)==(7,0,{5:1,11:1}):
            assert len(hits)==3 and all(t[3:]==(2,(3,),None) for t in hits)
        else:
            assert not hits,(p,q,J,hits)
        D=2*c(42) if J.get(7)==2 else 2*c(110) if J.get(11)==2 else 0
        extra=25 if (p,q,J)==(5,11,{7:2,13:1}) else 20
        T=raw(J)+w-D-min(F(11091,100000)+(n-1)*c(extra),
                         F(12653,100000)+max(1,n-2)*c(extra))
        if A0>A:assert T<((p-1)*A0+1)*c(p*p)+Q
        if (p,q,J)==(5,11,{7:1}):
            assert T<min(15*c(25),5*c(25)+8*c(125))+Q
        print('Sparse',p,q,J,'digits',f,A0,A,'cutoffs',a,b,'candidates',len(hits))
    print('Six-four sparse bounds passed.')


if __name__=='__main__':verify()
