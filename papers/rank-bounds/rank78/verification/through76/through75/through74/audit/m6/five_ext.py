"""Independent last step for M_7=7, J5=J11=1 with six fours."""
from itertools import product,combinations,combinations_with_replacement
from math import gcd
from collections import defaultdict
from hits import center,orbit

def k(x,p=5):
    return center(-x,p)

def verify():
    L=16*27*gcd(2**60-1,3**60-1)
    A,B=orbit(2,L),orbit(3,L)
    # Retain all representations, as shortened periods can coincide.
    terms=defaultdict(set)
    for (r,i),(t,h),u in product(A.items(),B.items(),(1,7,11,77)):
        if not i:continue
        d=(r*t*u)%L
        if abs(k(d))!=1:continue
        if abs(k(d,11))>2:continue
        vals=[min(16,r),min(27,t),gcd(u,7),gcd(u,11)]
        if 2*min(16,r)*min(27,t)*u<=max(vals)*(11 if d%11 else 5):continue
        terms[d].add((4+(i-4)%60 if i>=4 and h else i,h,u))
    def common(d,e):
        g=gcd(d,e,16*27*7*11)
        return not g%16 or not g%27 or 2*g>(55 if d%11 and e%11 else 5)
    for base,count in [((231,945,55,616,560,330),2),((2079,55,945,594,1540,540),0),
                       ((891,55,945,55,945,55,945),5)]:
        anchor=[x for x in base if x%5]
        cap=10-sum(k(d,11)**2 for d in base)
        pool=defaultdict(set)
        for d in terms:
            if k(d,11)**2>cap or not all(common(d,e) for e in anchor):continue
            pool[k(d)*d%L].add(d)
        target=1-sum(k(d)*d for d in anchor)
        reps=set();surv=set()
        for begin in combinations_with_replacement(sorted(pool),3-len(anchor)):
            end=(target-sum(begin))%L
            if end<begin[-1] or end not in pool:continue
            for extra in product(*(pool[r] for r in (*begin,end))):
                if sum(k(x,11)**2 for x in extra)>cap:continue
                T=(*anchor,*extra)
                if gcd(2*3*7*11,*T)!=1:continue
                if sum(k(x)*k(x,11) for x in T)!=-1:continue
                if not all(common(x,y) for x,y in combinations(T,2)):continue
                if len(set(T))==4 and sum(k(x) for x in T):continue
                for R in product(*(terms[d] for d in extra)):
                    shape=tuple(sorted(R))
                    reps.add(shape)
                    if not any(abs(k(x,7))<=2 and k(x)*k(x,7)<0 for x in T):continue
                    surv.add(shape)
        print('Initial hits',base,'H5 extensions',len(reps),'with negative scalar',len(surv))
        print('  exponent and cofactor sets',sorted(surv))
        assert len(reps)==count
        assert not surv or len(base)==7
        for R in surv:
            assert [a%60 for a,b,c in R]==[2,4,8]
            assert R[1][2]==1 and R[2][1:]==(0,11)
            # Here the second and third extra labels are outside P2.
            # Any sum including them has a unique lowest 2-adic valuation
            # and cannot vanish modulo M_2.
    print('All H5 checks passed')
if __name__=='__main__':
    verify()
