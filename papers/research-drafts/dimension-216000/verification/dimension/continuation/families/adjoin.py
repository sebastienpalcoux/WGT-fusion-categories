"""Uniform variable-prime test for divisors of 2^8 3^4 5^4 7^4.
Place check_profiles.py on PYTHONPATH. Python 3.10+, assertions enabled.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import prod, isqrt
import check_profiles as ch

base=(2,3,5,7)
N=16*9*25*49
assert N==176400
primes=[p for p in range(11,2*16*9) if all(p%i for i in range(2,isqrt(p)+1))]
# The original support array is for degrees < 300000. The mixed
# routine also asks for the support of the whole formal degree cap.
class Support:
    def __init__(self,old):self.old=old
    def __getitem__(self,d):
        if d<len(self.old):return self.old[d]
        return [q for q in base+tuple(primes) if d%q==0]
ch.primes=Support(ch.primes)

@lru_cache(None)
def profiles(m,p):
    # Ignore the extra cutoff from odd valuations three. This can only
    # enlarge the list and makes the first stage monotone under m | N.
    return list(ch.profiles(m*p,p,set()))
def exponents():
    for pos in (False,True):
        for e in product((0,*range(4,9-pos)),(0,3,4),(0,2,3,4),(0,2,3,4)):
            if (pos and e[0]==0) or e.count(0)>1:continue
            m=prod(t**(h//2) for t,h in zip(base,e))
            L=prod(t**(h%2) for t,h in zip(base,e))
            yield pos,e,m,L
def main():
    first={p:len(profiles(N,p)) for p in primes if profiles(N,p)}
    print('Primes tested',len(primes),'profile counts',first)
    assert first=={11:42,13:115,17:15}
    K=Counter()
    wins=[]
    for pos,e,m,L in exponents():
        for p in first:
            v=[]
            for prof in profiles(m,p):
                K[p,0]+=1
                if not ch.mixed(m*p,L,pos,p,*prof):continue
                K[p,1]+=1
                if not ch.intersections(m*p,L,pos,p,*prof):continue
                K[p,2]+=1
                v.append(prof)
            if v:wins.append((pos,e,p,v))
    print('p  generated  mixing  intersection')
    for p in first:print(p,*(K[p,i] for i in range(3)))
    for win in wins:print('Residual orbit list',*win)
    orbit11=(1,25200,((56,-1),)*4+((175,1),)*3+((1200,-1),)*2+((2100,1),))
    assert wins==[(False,(8,4,4,h),11,[orbit11]) for h in (2,4)]
    # For valuation two at 7, use the profile at that prime as well.
    m=16*9*25*11
    total=profiles(m,7)
    mixed=[z for z in total if ch.mixed(m*7,1,False,7,*z)]
    both=[z for z in mixed if ch.intersections(m*7,1,False,7,*z)]
    print(7,len(total),len(mixed),len(both))
    print('Residual orbit list at seven',both)
    assert both==[(1,39600,((99,-1),(225,-1),(225,-1),(330,-1),(440,1),(440,1)))]
    assert all(d%7==0 or d==1200 for d,h in orbit11[2])
    assert 1200 not in [d for d,h in both[0][2]]
    print('Two contradictions are given in the proof.')
if __name__=='__main__':
    assert __debug__
    main()
