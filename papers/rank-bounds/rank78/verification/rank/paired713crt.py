from itertools import product

def verify():
    tested=0
    for a,b in product(range(2,31),range(2,20)):
        u=5*2**a*3**b
        for p,q in ((7,13),(13,7)):
            x=p**3
            while x<=2*u+1:
                for s in (-1,1):
                    y=q**3
                    while y<=u*x+1:
                        tested+=1
                        assert (u*x-s)%y or (u*y-s)%x or (u//5*x*y-s)%5
                        y*=q*q
                x*=p*p
    assert tested==83908
    print('Paired seven and thirteen CRT tests',tested)

if __name__=='__main__':
    verify()
