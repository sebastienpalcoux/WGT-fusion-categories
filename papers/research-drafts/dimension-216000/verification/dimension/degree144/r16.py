"""Allowed corrections at ternary valuation one in a dyadic rank 16.
Output h, residue, condition.  Here d=4h with positive h,
the residue is that of K_3 d_P modulo 35 in physical signs,
and condition > 0 needs a second neutral position at four
times that parameter. The residue zero is always allowed.
"""
from rank8 import projected

def allowed():
    for shape,a,Q,O,R,U in projected():
        for j,x in enumerate(a):
            if j in R or x%8 != 4 or U[j]%35 == 0:
                continue
            h = 3*abs(x)//4
            residue = (9*U[j]*(1 if x>0 else -1))%35
            if shape[0] == '9' and any(a[i]%8 == 4 for i in R):
                for i,y in enumerate(a):
                    if i!=j and i not in R and y%8 == 4:
                        yield h,residue,3*abs(y)//4
            else:
                yield h,residue,0

if __name__ == '__main__':
    for record in sorted(set(allowed())):
        print(*record)

