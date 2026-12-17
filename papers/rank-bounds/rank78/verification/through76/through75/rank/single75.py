"""One pure run at 7 beside packets of index 1 at 5,11,13."""
def verify():
    for a in range(2,110):
        for b in range(2,110):
            U=715*2**a*3**b
            for s in (-1,1):
                P=343
                while (U-s)%P==0:
                    assert any((U//p*P-s)%p for p in (5,11,13))
                    P*=49
    print("Sparse seven beside five, eleven and thirteen   no simultaneous small exponents")

if __name__=="__main__":
    verify()
