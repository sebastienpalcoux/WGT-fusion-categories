"""Five-point calculation for Fi23.
Python 3.11+, assertions enabled, SymPy. No GAP installation required.
The centralizer orders and selected rational character rows below
are from GAP CTblLib 1.3.11, ordinary table Fi23, in table order.
Identifying these inputs is external to the arithmetic argument.
"""
from fractions import Fraction as F
import sympy as S
from math import prod
from sympy import Rational as Q, Matrix

central = (
        4089470473293004800, 129123503308800, 73574645760, 318504960, 13756055040, 1632586752, 37791360, 944784, 5806080, 331776,
        92160, 36864, 25200, 39191040, 5038848, 622080, 373248, 279936, 248832, 155520,
        62208, 41472, 34992, 15552, 10368, 5184, 3888, 1296, 840, 384,
        384, 384, 17496, 5832, 5832, 1458, 162, 1200, 240, 240,
        44, 8640, 3456, 3456, 2592, 2592, 1152, 1152, 864, 576,
        432, 288, 288, 216, 144, 72, 78, 78, 84, 56,
        360, 90, 32, 32, 17, 648, 324, 216, 216, 216,
        216, 54, 54, 120, 40, 42, 44, 44, 44, 23,
        23, 48, 48, 48, 26, 26, 27, 28, 120, 60,
        30, 35, 36, 36, 39, 39, 42, 60,
    )
tab = {
    1: (
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1,
    ),
    2: (
        782, 78, 78, 14, -1, 53, 26, -1, 6, 14,
        6, -2, 7, 15, -3, 15, -3, 6, 5, 14,
        5, -1, -3, 6, 2, 2, 5, -1, 5, 2,
        2, 2, -1, 8, -1, -1, 2, 3, 3, -1,
        1, 3, 5, -1, -3, 5, 1, -1, 2, 3,
        0, 1, -2, -1, 0, 1, 2, 2, 1, 1,
        4, 1, 0, 0, 0, 3, 0, -1, -1, 0,
        3, -1, 0, 1, 1, -1, 1, 1, 1, 0,
        0, -1, -1, -1, 0, 0, -1, -1, 0, 0,
        -1, 0, -1, 0, -1, -1, 1, -2,
    ),
    3: (
        3588, -572, 196, 4, 78, -57, 51, -3, -28, 20,
        4, 4, 13, -50, -5, -2, 7, 13, 7, -11,
        -5, -2, -5, 7, -5, 1, 7, 1, 4, 0,
        0, 4, -3, -3, 6, -3, 3, 3, 1, -1,
        2, -10, -1, 2, -1, -7, -5, 2, -1, -2,
        -1, 1, 1, -1, 1, 1, 0, 0, 2, 0,
        -2, 1, 0, 0, 1, -2, 1, -2, 1, 1,
        -2, 1, 1, -3, -1, 1, -2, 0, 0, 0,
        0, 0, 1, 0, 0, 0, 0, 0, -2, 0,
        -1, -1, -1, -1, 0, 0, -1, 0,
    ),
    4: (
        5083, 923, 155, -37, 169, -20, 34, 7, 27, 11,
        -5, -5, 8, 41, 32, -7, 20, -4, -4, -4,
        8, -7, 5, 2, 2, -4, 5, -1, 1, -1,
        -1, 3, 7, -2, 7, -2, 1, -2, 0, -2,
        1, 9, -4, 5, 0, 2, 4, 5, 2, 1,
        0, -2, 4, -1, -2, 1, 0, 0, -1, 1,
        -1, -1, -1, -1, 0, -1, 2, -1, -1, 2,
        -1, 2, -1, 2, 0, 1, 1, -1, -1, 0,
        0, -1, 0, -1, 0, 0, 1, -1, 3, 1,
        1, 1, -1, 0, 0, 0, -1, -1,
    ),
    5: (
        25806, -2354, 462, -50, 183, 291, 75, 21, -42, 30,
        -10, -2, 6, -41, -5, 39, 3, -23, -29, 25,
        -5, 7, -5, 3, -5, 1, 7, 1, 4, -2,
        -2, 2, -6, 12, 3, 3, 0, -4, 2, 0,
        0, -9, 3, 3, 3, 3, -5, 3, 3, -1,
        -3, -5, 1, 3, -1, 1, 1, 1, -2, 0,
        3, 0, 0, 0, 0, 1, -2, 1, -2, 0,
        3, 1, -2, -2, 0, 1, 0, 0, 0, 0,
        0, 1, -1, 1, -1, -1, 0, 0, -1, -1,
        0, -1, 0, 0, 1, 1, 1, 1,
    ),
    6: (
        30888, 3432, 616, 168, 351, 270, 108, 27, 56, 24,
        24, 8, 13, 111, 30, 31, 22, 30, 30, 30,
        6, 15, 3, 4, 12, 6, 3, 3, 4, 4,
        4, 0, 0, 9, 9, 0, 0, 7, 1, 3,
        0, 11, 6, 3, 2, 6, 2, 3, 0, 3,
        2, 2, 2, 3, 0, -1, 0, 0, 2, 0,
        1, -2, 0, 0, -1, 3, 3, 3, 0, 1,
        1, 0, 0, 1, -1, 1, 0, 0, 0, -1,
        -1, 1, 0, 1, 0, 0, 0, 0, 1, 1,
        0, -1, 0, -1, 0, 0, -1, 1,
    ),
    10: (
        274482, -78, 2738, 306, -351, 1107, 216, -27, -6, 66,
        26, 2, 7, -15, 3, 65, 11, -6, 3, 66,
        27, -15, 3, 20, 0, 6, 3, -3, 5, 2,
        2, -2, 0, 18, -9, 0, 0, -3, 3, 1,
        -1, -3, 3, -3, 3, 3, -1, -3, 0, 5,
        0, -1, 2, -3, 2, -1, 0, 0, -1, 1,
        4, 1, 0, 0, 0, -3, 0, -3, 0, 2,
        -1, 0, 0, -1, 1, -1, -1, -1, -1, 0,
        0, -1, 1, -1, 0, 0, 0, 1, 0, 0,
        1, 0, 0, 0, 0, 0, -1, 2,
    ),
    11: (
        279565, 5005, 2189, -243, -182, 1087, 250, -20, 21, 61,
        -11, -3, 15, 154, -17, 74, -25, 28, 15, 60,
        -9, -6, 10, 2, -6, -12, 6, 0, 6, -3,
        -3, 1, 7, 16, -2, -2, 1, 5, -1, -3,
        0, 6, 7, -2, 3, 7, 3, -2, -2, -2,
        0, 3, 0, -2, -2, 0, 0, 0, 0, -2,
        3, 0, -1, -1, 0, 4, -2, 0, 3, -4,
        2, 0, 1, 1, -1, 0, 0, 0, 0, 0,
        0, 0, 1, 0, 0, 0, 1, 0, -1, -1,
        0, 1, 1, 0, 0, 0, 0, 1,
    ),
}

N = [1,782,25806,30888,274482,279565]
d = N[1]
D = S.diag(*N)
J = range(len(N))
w = S.Symbol('w')
eps = Matrix([1,1,-1,1,1,-1])


def character_check():
    def inv(*xs):
        return sum(F(prod(values),k) for k,values in zip(central,zip(*xs)))
    for r in tab.values():
        assert len(r)==len(central)
        for s in tab.values():
            assert inv(r,s)==int(r is s)
    rows = [tab[i] for i in (1,2,5,6,10,11)]
    assert N==[r[0] for r in rows] and sum(N)==d*d
    assert all(x*x == sum(v) for x,v in zip(tab[2],zip(*rows)))
    adj = Matrix([[inv(tab[2],a,b) for b in rows] for a in rows])
    assert adj == Matrix([[0,1,0,0,0,0],[1,1,1,1,1,1],[0,1,1,0,1,1],
                          [0,1,0,1,1,1],[0,1,1,1,2,1],[0,1,1,1,1,2]])
    for i,j,k in ((1,2,3),(2,2,2),(2,3,3)):
        assert inv(rows[i],rows[j],rows[k])==0
    assert sum(F(1,k) for k in central)==1
    assert central[0]//central[1]==31671
    deg = [tab[i][0] for i in range(2,7)]
    def express(r,j):
        if j==len(deg):
            if r==0:
                yield ()
        else:
            for i in range(r//deg[j]+1):
                for v in express(r-i*deg[j],j+1):
                    yield (i,)+v
    assert list(express(31670,0)) == [(1,0,0,0,1)]
    return D.inv()*Matrix([r[1] for r in rows]),adj


def bval(R,i,j,k):
    return S.cancel(N[i]*N[j]*N[k]*sum(
        R[i,h]*R[j,h]*R[k,h]/N[h]**2 for h in J))


def rotation(r):
    e,y = Matrix([1,0,0,0,0,0]),S.ones(6,1)
    f=(y.T*D*r)[0]/d
    assert f==Q(78**2,d)
    U0=Matrix([f,w,0,(d-f-d*w)/N[3],0,0])
    roots=S.solve((U0.T*D*U0-r.T*D*r)[0],w)
    assert set(roots)=={Q(352,391),Q(-1054240,1238297)}
    solutions=[]
    def reflect(p):
        return (p*p.T*D)/(p.T*D*p)[0]
    def tests(C):
        return [bval(C,*ij) for ij in ((1,2,3),(2,2,2),(2,3,3))]
    for t in roots:
        v = U0.subs(w,t)
        A = Matrix.hstack(e,y,r,v)
        B = Matrix.hstack(y/d,d*e,v,r)
        left = (A.T*D*A).inv()*A.T*D
        p,q = (A.T*D).nullspace()
        plus = B*left + S.eye(6)-A*left
        minus = B*left - S.eye(6)+A*left
        for C in (plus,minus,plus-2*reflect(q)):
            if not any(tests(C)):
                assert C==plus and t==Q(352,391)
                solutions.append(C)
        C = (plus-2*reflect(p+w*q)).applyfunc(S.cancel)
        polys = [S.Poly(u.as_numer_denom()[0],w) for u in tests(C)]
        assert [z.degree() for z in polys]==[6,6,6]
        assert polys[0].gcd(polys[1]).gcd(polys[2]).degree()==0
    assert len(solutions)==1
    R=solutions[0]
    assert R*R==S.eye(6) and R.T*D==D*R and R*eps==eps
    assert (eps.T*D*y)[0]==d
    assert list(R[:,1])==[1,Q(39,440),-Q(5,44),Q(49,440),-Q(1,88),Q(1,110)]
    return R


def five(R,adj):
    M=Matrix(len(N),len(N),lambda i,j:bval(R,i,j,1))
    assert all((M[i,j]!=0)==(adj[i,j]!=0) for i in J for j in J)
    def coeff(i,j,k,t):
        if not (M[i,j] and M[j,k]):
            return 0
        if i==1:
            return M[j,k]*R[j,1]
        if k==1:
            return M[i,j]*R[j,1]
        if j==1:
            return N[i]*R[i,1]*R[k,1]*R[i,k]
        assert j!=0
        return S.Symbol('hk'[t]+str(min(i,k))+str(j)+str(max(i,k)))
    H,K = [[Matrix(len(N),len(N),lambda i,k:coeff(i,j,k,t)) for j in J]
           for t in (0,1)]
    eq = [H[j][i,k]-sum(R[r,i]*K[k][r,j] for r in J)
          for i in J for j in J for k in J]
    var=sorted(set.union(*(u.free_symbols for u in eq)), key=lambda x:(str(x)[0]=='h', str(x)))
    A,Y=S.linear_eq_to_matrix(eq,var)
    T,piv=A.row_join(Y).rref()
    free=[x for i,x in enumerate(var) if i not in piv]
    assert len(var)==64 and len(piv)==62 and len(var) not in piv
    assert list(map(str,free))==['h545','h555']
    u,v=free
    sol={var[i]:T[j,-1]-sum(T[j,k]*var[k] for k in range(i+1,len(var)))
         for j,i in enumerate(piv)}
    H=[x.subs(sol) for x in H]
    K=[x.subs(sol) for x in K]
    assert H==K
    def defect(j):
        I=[i for i in J if M[i,j]]
        L=S.diag(*[M[i,j] for i in I])
        return I,H[j].extract(I,I)*L.inv()*K[j].extract(I,I)-L
    L2=[2112*u+1760*v-28591875,103488*u+86240*v+259614225]
    L3=[880*u+1056*v+6999291,2591600*u+3109920*v-65473426629]
    for i,fac in [(2,L2),(3,L3)]:
        ix,E=defect(i)
        j=ix.index(i)
        assert S.cancel(E[j,j]/prod(fac)).is_Rational
        assert E[j,j].expand()!=0
    survivors=[]
    for f in L2:
        for g in L3:
            dct=S.solve([f,g],[u,v],dict=True)
            assert len(dct)==1
            t=dct[0]
            ranks=[defect(j)[1].subs(t).rank() for j in J]
            if all(rank<=sum(max(adj[i,j]-1,0) for i in J)
                   for j,rank in enumerate(ranks)):
                assert ranks == [0,0,0,0,1,1]
                survivors.append(t)
            else:
                assert ranks[4] == 2
    assert survivors==[{u:Q(686205,11),v:-Q(1875627,32)}]
    for j in J:
        assert H[j].subs(survivors[0])*eps == eps[j]*S.diag(*eps)*M[:,j]


if __name__=='__main__':
    r,adj=character_check()
    five(rotation(r),adj)
    print("Fi23: class constraint, rotation, five-point equations and signs checked")


