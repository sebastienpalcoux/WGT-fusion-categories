from itertools import product

def matches(q,t,j):
    for a,b in product(range(2,61),range(2,51)):
        U=35*2**a*3**b
        for x,y in ((q,t),(t,q)):
            P=x**3
            while P<=2*U+1:
                for s in (-1,1):
                    Q=y**3
                    while (U*P-s)%Q==0:
                        if P<Q and (U*Q-s)%P==0 and all((U//p*P*Q*r-s)%p==0 for p,r in ((5,1),(7,j))):
                            yield a,b,P,Q,s
                        Q*=y*y
                P*=x*x
PAIRS=((11,13),(11,17),(11,19),(11,23),(13,17),(13,19))
def verify():
    for q,t in PAIRS:
        for j in (1,2):
            assert not list(matches(q,t,j)), (q,t,j)
    for a,b,s in product(range(60),range(60),(-1,1)):
        if all((2**a*3**b*(5005//p)-s)%p==0 for p in (7,11,13)):
            assert a%2==b%2==1
    print("Lifting two large sparse primes beside 5 and 7   no small exponent pairs")
if __name__=='__main__':verify()
