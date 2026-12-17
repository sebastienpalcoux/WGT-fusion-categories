"""Further sparse-prime projections with at most four digit units."""
import powers78
cases=((5,1001,9),(7,55,51),(7,95,51),(13,55,51),(11,91,51),(11,665,51),(13,595,51),(17,455,51))
def verify():
    for p,K,n in cases:
        T=powers78.large(p,K)
        assert T>2**79
        if n<50:assert not powers78.small(p,K,n)
        print('large sparse',p,K,n,T)
if __name__=='__main__':verify()
