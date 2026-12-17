from itertools import product

def matches(q,t):
    for a,b in product(range(3,41),range(2,31)):
        U=5*q*2**a*3**b
        for x,y in ((7,t),(t,7)):
            P=x**3
            while P<=2*U+1:
                for s in (-1,1):
                    Q=y**3
                    while (U*P-s)%Q==0:
                        if P<Q and (U*Q-s)%P==0 and all((U//p*P*Q-s)%p==0 for p in (5,q)):
                            yield a,b,P,Q,s
                        Q*=y*y
                P*=x*x
def verify():
    for q,t in ((11,13),(13,11),(11,17)):
        assert not list(matches(q,t))
    print("Paired CRT, six primes   no small exponent pair")

if __name__=='__main__':
    verify()
