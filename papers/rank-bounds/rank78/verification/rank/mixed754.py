def verify():
    """Check the numerical margins of the four-fours mixed-seven proof."""
    from fractions import Fraction as F

    w=F(1,64)
    def c(b): return w-F(1,b*b)
    R=F(1,10**8)+F(1,4)+F(1,5)+F(1,11)+54*w-1
    assert 1/F(4*9*385)**2<F(1,10**8)
    assert R<F('0.384660')<min(48*c(14),33*w-F(6,49))
    for x in (0,1):
        C=2*x*(c(30)+c(6))+(4-2*x)*c(20)+c(55)
        D=(1+x)*c(12)
        G=min(c(245)-c(20),2*(c(245)-c(30)))
        L=12*(c(14)+c(98))
        E=2*(c(42)-c(12))+c(14)
        H=L+C+D+G+c(42)-c(12)
        P=28*c(14)+C+D+E+2*x*(c(42)-c(20))
        print(x, H, float(H), P, float(P))
        assert H>F('0.38471') and P>F('0.3854')
    for a in range(2,62):
        for b in range(2,62):
            M=2**a*3**b*385
            for xi in (-1,1):
                if any((M//p+xi)%p for p in (5,11)):continue
                assert (a+b)%2 and -xi==(-1)**(a+1)
                if M//14%7 in (1,6):
                    assert (M//14-xi)%7==0
