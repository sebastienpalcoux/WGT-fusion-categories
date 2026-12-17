"""Independent check of the rank 78 two-sparse profile (#47, job 25).
From verification/frontier/audit, run python3 -B complete79.py ../rank [ordinary|sanitized]
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

assert __debug__
src = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(src))
import census
from sparse76 import few
from fewtwo79 import both

def c(x):
    return F(1,64)-F(1,x*x)

def L(p,t):
    return min(p*i*c(p*p)+(p-1)*(t-i)*c(p**3) for i in range(1,t+1))

R = F(1,10**8)+F(4,16)+F(73,64)-1-3*c(36)
assert (R-7*c(49))//c(25) == 17
assert (R-5*c(25))//c(49) == 18
pairs = [(i,j) for i,j in product(range(1,5),range(1,7)) if L(5,i)+L(7,j)<=R]
assert pairs == [(1,1),(1,2),(2,1),(2,2),(3,1)]
print("Allowance", R, "digit sums", pairs)
bounds = ((44,2),(2,80))
for p,q,A in ((5,7,3),(7,5,2)):
    assert not list(few(p,A,1,q,{},(2,2),(44,80)))
assert not list(both(5,7,2,2,(44,80),(2,2)))
print("No two-prime residue solution below both cutoffs")

tag='dual=(r<=74 || (m==4 && r<=78))'
source=(src/'search.cpp').read_text()
assert source.count(tag)==1
source=source.replace(tag,tag+' && digit[2]+digit[3]<=3')


mode=sys.argv[2] if len(sys.argv)>2 else 'ordinary'
flags={'ordinary':['-O3'],'sanitized':['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']}[mode]
with TemporaryDirectory() as work:
    path=Path(work)
    (path/'search.cpp').write_text(source)
    programs={}
    grand=0
    count=0
    for a,b in pairs:
        for u,v in (bounds if (a,b)!=(1,1) else ((2,2),)):
            row=(78,4,4,2,3,5,7,1,6,0,0,0,0,1,u,v,3,3,1,1,a,b,0)
            assert len(row)==23
            pending={}
            old=0
            count+=1
            for K in (3000, 28000, 80000, 350000, 3000000, 30000000, 300000000):
                big=K>30000000 or census.needs_wide(row,K)
                if big not in programs:
                    programs[big]=path/('wide' if big else 'fast')
                    links=['-DWIDE','-lgmpxx','-lgmp'] if big else []
                    subprocess.run(['g++','-std=c++17',*flags,str(path/'search.cpp'),*links,'-o',str(programs[big])],check=True)
                pending,visits=census.sweep(programs[big],[(25,row)],K,old,pending)
                grand+=visits
                print('Digits',a,b,'lows',u,v,'cutoff',K,'GMP',int(big),
                      'visits',visits,'pending',len(pending.get(25,())),flush=True)
                old=K
                if not pending:break
            assert not pending
    print(count,'runs',grand,'total visits. No leaf or open interval.')

