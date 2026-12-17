from sparse76 import few

def verify():
    assert not list(few(17,1,1,None,{5:1,7:1,11:1},low=(2,2),high=(120,120)))
    print('Six prime factors, sparse seventeen   small exponents 0')

if __name__=='__main__':
    verify()
