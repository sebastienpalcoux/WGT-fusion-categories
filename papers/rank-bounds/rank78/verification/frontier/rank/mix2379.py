"""The effective triple at seven, packet primes eleven and twenty-three."""
from mixtriple77 import PERIODS, stage, modulus, trace, exact, moments


def verify():
    P, Q = (2,3,5), (11,23)
    for j in (1,2):
        prev=None
        counts=[]
        for n in PERIODS:
            prev=stage(P,Q,j,n,prev)
            counts.append(len(prev[1]))
        H=modulus(P,n)[1]
        totals=[0,0,0]
        cubic=[]
        for row in sorted(prev[1]):
            if not all(trace(P,Q,j,row,H,i) for i in range(3)):
                continue
            D=tuple(exact(P,z,H) for z in row)
            if None in D:
                assert row==((5+j,0,1,253),(1,3,5,1),(0,3,0,253))
                assert D==(j*80960,None,6831)
                D=(j*80960,168750,6831)
            totals[0]+=1
            for length,B,R in moments(Q,j,D):
                totals[length-1]+=1
                if length!=3:continue
                assert R>0 and R%(7*B)==0
                cubic.append((B,R//(7*B)))
                for t in range(1,1+R//(7*B)):
                    M=7*B*t
                    if R%M:continue
                    assert not any(all((M//p*l+e)%p==0 for p,l in
                               ((7,j),(11,1),(23,1))) for e in (-1,1))
        assert totals==([9,4,4] if j==1 else [17,8,5])
        assert cubic==[(20493000,1)]+[(91080,t) for t in (1,8,27,64)[:2+j]]
        print('Index',j,'lifts',counts,'after traces and moments',totals,
              'cubic data',cubic,'CRT survivors 0')


if __name__=='__main__':verify()
