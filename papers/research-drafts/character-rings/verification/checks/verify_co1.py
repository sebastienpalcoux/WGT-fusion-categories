"""Exact rotation and five-point calculations for the first Conway group.
Run with assertions enabled. Tested with Python 3.11+, SymPy 1.14.0,
python-flint 0.9.0 and Singular 4.4.1 (executable Singular on PATH).
No GAP installation required. Data below are the centralizer orders and
rational rows 3, 2, 6, 7 and 9 of Co1 in GAP CTblLib 1.3.11.
The identification of these ordinary data is external to this check.
"""
from itertools import combinations, combinations_with_replacement as pairs
from math import lcm, prod
from functools import cache
import subprocess
from flint import fmpq, fmpq_mpoly_ctx
import sympy as S
from sympy import Matrix, Rational as Q

central = (
    4157776806543360000, 89181388800, 2012774400, 389283840, 1345036492800, 58786560, 12597120, 544320, 371589120, 1179648,
    737280, 294912, 48384, 15360, 3024000, 36000, 15000, 9953280, 483840, 155520,
    155520, 20736, 15552, 3456, 1440, 576, 17640, 1176, 92160, 6144,
    6144, 2048, 768, 768, 1944, 486, 486, 9600, 1200, 1200,
    600, 600, 160, 66, 138240, 9216, 4608, 2592, 1728, 864,
    576, 288, 288, 288, 288, 72, 48, 156, 168, 56,
    5400, 900, 180, 90, 30, 64, 64, 216, 54, 54,
    480, 40, 20, 252, 63, 21, 22, 23, 23, 576,
    192, 144, 96, 48, 24, 52, 28, 28, 120, 60,
    60, 30, 30, 33, 35, 36, 39, 39, 40, 84,
    60,
)
row3 = (
    299, 43, -13, 11, 65, 20, 2, -1, 27, -5,
    11, 3, -1, -1, 14, 9, -1, 1, 5, 10,
    10, 4, -2, 2, -1, -1, 5, 5, -5, 3,
    7, -1, 3, -1, 2, -1, 5, -2, 2, -3,
    3, 3, 1, 2, 9, 1, -3, 0, 0, -1,
    -2, 2, 2, 0, 4, -1, -1, 0, 1, 1,
    5, 0, -1, 0, 2, 1, 1, -2, 1, 1,
    2, -1, 1, 2, -1, -1, 0, 0, 0, 1,
    1, -2, -1, 0, 0, 0, -1, -1, 1, 0,
    -1, 0, 0, -1, 0, 0, 0, 0, 0, -2,
    -1,
)
row2 = (
    276, 20, 12, -12, 78, 15, 6, 0, 36, 4,
    4, -4, 0, 0, 21, 6, 1, 14, -6, 5,
    14, -1, 2, -3, 0, 0, 10, 3, 4, -4,
    8, 0, 0, 0, 6, 0, 3, 5, -3, 2,
    0, 5, -2, 1, 6, -2, 2, 0, 3, 0,
    1, -2, 1, -1, 4, 0, 0, 3, -2, -1,
    3, 3, 0, 0, 1, -2, 2, 2, 2, -1,
    1, 0, -1, 1, 1, 0, -1, 0, 0, -2,
    2, 1, 0, -1, 0, -1, 1, 0, -1, -1,
    0, 0, -1, 1, 0, 0, 0, 0, -1, 1,
    1,
)
row6 = (
    17250, 610, 90, 66, 285, 141, -30, 0, 50, 18,
    50, 10, -6, 6, 0, 25, 0, -35, 9, 19,
    10, 13, -2, 3, 0, 0, -5, 9, 10, 2,
    6, -2, 6, 2, -3, 0, 3, 0, 0, 5,
    5, 0, 1, 2, 5, -3, 1, -4, 5, 3,
    3, 2, -1, 1, 0, 0, 0, -1, -1, 1,
    0, -5, 0, 1, 0, 0, 0, 1, -2, 1,
    0, 1, 0, -2, 1, 0, 0, 0, 0, 1,
    -3, 1, -1, -1, 0, -1, 1, 1, 0, -1,
    0, -1, 0, -1, 0, -1, -1, -1, 0, 2,
    0,
)
row7 = (
    27300, 420, 156, 132, 1794, 48, 30, 0, 308, 20,
    20, 12, 0, 0, 90, 10, 0, 66, 30, 30,
    30, 0, 6, 6, 0, 0, 14, 0, 20, 12,
    8, 0, 0, 0, 3, 0, 6, 10, 6, 6,
    0, 0, 2, -2, 26, 2, 6, 2, -4, 0,
    2, 2, 2, 0, 2, 0, 0, 0, 2, 0,
    9, 4, 0, -2, 0, 2, -2, 3, 0, 0,
    -2, 0, 0, 2, -1, 0, 0, -1, -1, 2,
    2, 2, 0, 0, 0, 0, 0, 0, 1, 0,
    0, 0, 0, 1, -1, -1, 0, 0, 0, 2,
    1,
)
row9 = (
    44275, 755, -77, -77, 2002, 175, -5, 1, 307, -13,
    35, -13, 7, -5, 70, 30, 0, -46, -14, 35,
    35, -1, -1, -5, 1, 1, 0, 7, -5, -5,
    19, 3, -1, -1, -5, 1, 7, -10, -2, -2,
    0, 0, -2, 0, 34, 2, 2, 1, -5, -2,
    -1, -1, -1, -1, 5, 1, 1, -3, 0, -1,
    7, -3, 1, 0, 0, -1, -1, -1, -1, -1,
    2, 0, 0, 0, 0, 1, 0, 0, 0, -2,
    -2, 1, 2, 1, -1, 1, -1, 0, -1, 1,
    1, 0, 0, 0, 0, 1, 0, 0, 0, 0,
    -1,
)

N = [1, 299, 276, 17250, 27300, 44275]
d = N[1]
J = range(6)
I = range(1, 5)
D = S.diag(*N)
eps = Matrix([1, 1, -1, 1, 1, -1])
vanish = [(1,2,3),(1,2,4),(1,3,4),(2,2,3),(2,2,5),(2,3,4)]


def data():
    rows = [(1,)*len(central), row3, row2, row6, row7, row9]
    assert len(central) == 101
    sizes = [central[0]//n for n in central]
    assert all(central[0] % n == 0 for n in central)
    assert sum(sizes) == central[0] == 4157776806543360000
    def inv(*ix):
        return Q(sum(s*prod(v) for s,*v in zip(sizes,*(rows[i] for i in ix),
                                                 strict=True)),central[0])
    assert all(inv(i,j)==int(i==j) for i in J for j in J)
    assert [r[0] for r in rows] == N
    assert all(x*x==sum(v) for x,v in zip(row3,zip(*rows)))
    assert [t for t in pairs(range(1,6),3) if not inv(*t)] == vanish
    n = Matrix(6,6,lambda i,j:inv(i,j,1))
    assert n == Matrix([[0,1,0,0,0,0],[1,1,1,1,1,1],[0,1,1,0,0,1],
                        [0,1,0,1,0,1],[0,1,0,0,1,1],[0,1,1,1,1,2]])
    return n


def singular(variables, equations, prime, checks):
    # Only polynomial equations, each cleared of its denominators.
    # We also record the denominators for finite field calculations.
    names = tuple(map(str,variables))
    ctx = fmpq_mpoly_ctx.get(names)
    val = dict(zip(variables,ctx.gens()))
    @cache
    def convert(x):
        if x in val:
            return val[x]
        if x.is_Rational:
            return ctx.constant(fmpq(int(x.p),int(x.q)))
        if x.is_Add:
            return sum(map(convert,x.args))
        if x.is_Mul:
            return prod(map(convert,x.args))
        assert x.is_Pow and x.args[1].is_Integer and x.args[1]>=0
        return convert(x.args[0])**int(x.args[1])
    def expr(f):
        f = convert(S.sympify(f))
        den = lcm(*(int(c.denominator) for c in f.coeffs()))
        assert not prime or den%prime != 0
        return str(f*den).replace(" ","")
    polys = list(map(expr,equations))
    program = [f"ring RR={prime},("+",".join(names)+"),dp;",
               "option(intStrategy);option(redSB);",
               "ideal II="+",\n".join(polys)+";",
               "ideal GG=std(II);", "print(\"START\");"]
    expected = []
    for op,x,n in checks:
        program.append(op.replace('@',expr(x))+";")
        expected.append(str(n))
    program.extend(['print("FINISHED");','quit;'])
    result = subprocess.run(["Singular","-q"],input='\n'.join(program)+'\n',
                            check=True,capture_output=True,text=True)
    out = result.stdout
    assert "?" not in out and not result.stderr, (result.stderr,out[-500:])
    assert out.split("START\n")[1].split("FINISHED")[0].split()==expected, out[-500:]


def moments():
    a,x,y,w = var = S.symbols('a x y w')
    z = (-1-d*a-N[2]*x-N[3]*y-N[4]*w)/N[5]
    h = Matrix([1,a,x,y,w,z])
    def mom(r):
        return sum(n*t**r for n,t in zip(N,h))
    def f(t):
        return (z-a)*t**3+a*(1+a-z)*t**2+z*(a-1)*t
    u = Matrix([a*a,mom(4)/d,f(x),f(y),f(w),0])
    u[5]=(d-sum(N[i]*u[i] for i in range(5)))/N[5]
    eq = [mom(2)-d,mom(3)-d*a**2,
          sum(N[i]*h[i]**2*u[i] for i in J)-mom(5),
          (u.T*D*u)[0]-mom(6)]
    assert [S.Poly(t,*var).total_degree() for t in eq]==[2,3,6,8]
    # The leading homogeneous forms have only the zero affine point.
    high = [sum(c*prod(x**i for x,i in zip(var,m))
                for m,c in S.Poly(f,*var).terms() if sum(m)==deg)
            for f,deg in zip(eq,(2,3,6,8))]
    singular(var,high,1000003,[('dim(GG)',0,0)])
    checks = [('vdim(GG)',0,288)]
    checks += [('vdim(std(GG+ideal(@)))',h[i]-q,0)
               for i in range(1,6) for q in [0,1]]
    singular(var,eq,1000003,checks)

def rotation():
    base = Q(1,d*(d-1))
    C,T = Q(d+1,4*d*(d-1)), Q(1,4*d*(d-1)**2)
    P = S.zeros(6)
    for i,j in pairs(I,2):
        P[i,j] = P[j,i] = S.Symbol(f'z{i}{j}')
    var = sorted(P.free_symbols,key=str)
    for i in range(1,6):
        P[5,i] = P[i,5] = -sum(P[i,k]*N[k] for k in I)/N[5]
    assert P*Matrix(N)==S.zeros(6,1)
    def default(sign):
        return Matrix(6,6,lambda i,j:Q(N[j],d) if not i*j else
                      sign*(int(i==j)-Q(N[j],d*(d-sign))))
    R = default(1)-2*P*D
    L = (R-default(-1))*D.inv()/2
    def b(R,i,j,k):
        return N[i]*N[j]*N[k]*sum(R[i,t]*R[j,t]*R[k,t]/N[t]**2 for t in J)
    assert all(b(default(k),1,2,3) for k in [1,-1])
    extra = [T+(P[1,i]+P[1,j]+2*C)*P[i,j]-P[1,i]*P[1,j]
              for i,j in combinations([2,3,4],2)]
    sol = [Q(2700,3430427),-Q(75,89102),-Q(3,23989),Q(3,42614),
           Q(1925,2138448),Q(11,82248),-Q(7,92976),Q(143,7196700),
           -Q(1,89400),Q(161,25568400)]
    W = P*D*P-P
    q = R[:,1].applyfunc(lambda u:u*u)
    sq = R*q-q
    for rank in [1,2,3]:
        equations = extra.copy() if rank==2 else []
        equations += [(P*D).trace()-rank]
        equations += [W[i,j] for i,j in pairs(I,2)]
        equations += [sq[i] for i in I]
        equations += [b(R,*ijk) for ijk in vanish]
        for r,H in [(rank,P),(4-rank,L)]:
            if r<=2:
                equations += [H.extract(i,j).det() for i,j in
                              pairs(list(combinations(I,r+1)),2)]
        if rank==1:
            checks = [('vdim(GG)',0,1)]
            checks += [('reduce(@,GG)',v-t,0) for v,t in zip(var,sol)]
        else:
            checks = [('reduce(@,GG)',1,0)]
        singular(var,equations,0,checks)
        print('Verified the rotation calculation in rank',rank,flush=True)
    R = R.subs(dict(zip(var,sol)))
    assert R*R==S.eye(6) and D*R==R.T*D
    assert R*eps==eps and sum(v*w for v,w in zip(eps,N))==d
    assert list(R[:,1])==[1,Q(81,154),Q(1,2),Q(1,14),-Q(1,22),-Q(1,154)]
    return R,Matrix(6,6,lambda i,j:b(R,i,j,1))

def five(R,M,n):
    assert all(bool(M[i,j])==bool(n[i,j]) for i in J for j in J)
    def coeff(i,j,k,t):
        if not (M[i,j] and M[j,k]):
            return 0
        if i==1:
            return M[j,k]*R[j,1]
        if k==1:
            return M[i,j]*R[j,1]
        if j==1:
            return N[i]*R[i,1]*R[k,1]*R[i,k]
        return S.Symbol('hk'[t]+str(min(i,k))+str(j)+str(max(i,k)))
    H,K = [[Matrix(6,6,lambda i,k:coeff(i,j,k,t)) for j in J] for t in (0,1)]
    eq = [H[j][i,k]-sum(R[r,i]*K[k][r,j] for r in J)
          for i in J for j in J for k in J]
    var = sorted(set.union(*(u.free_symbols for u in eq)),key=str)
    sol = S.linsolve(eq,var)
    assert len(var)==38 and len(sol)==1
    sol = dict(zip(var,next(iter(sol))))
    assert all(x.is_Rational for x in sol.values())
    for j in J:
        V = H[j].subs(sol)
        assert V==K[j].subs(sol)
        assert V*eps==eps[j]*S.diag(*eps)*M[:,j]
        ix = [i for i in J if M[i,j]]
        W = V.extract(ix,ix)
        L = S.diag(*[M[i,j] for i in ix])
        assert (W*L.inv()*W-L).rank()==int(j==5)


if __name__=='__main__':
    n = data()
    moments()
    R,M = rotation()
    five(R,M,n)
    print("Co1: moments, rotation and slide equations checked")

