from itertools import product

def verify():
    proj=[(a,b,h,k,e) for a,b,h,k,e in product(range(12),range(12),range(6),range(2),(1,-1))
          if all((2**a*3**b*5*7**(2*h+1)*13**(2*k+1)//d+e)%p==0 for d,p in
                 [(5,5),(7**(2*h+1),7),(13**(2*k+1),13)])]
    assert len(proj)==12
    assert all(a%2==b%2==0 and e==-1 and (a+2*h)%12==0 for a,b,h,k,e in proj)
    tested=0
    survivors=[]
    for a,b in product(range(2,81,2), range(2,81,2)):
        U=5*2**a*3**b
        for p,q in ((7,13),(13,7)):
            X=p**3
            while X<=2*U+1:
                Y=q**3
                while (U*X-1)%Y==0:
                    tested+=1
                    if (U*Y-1)%X==0 and (U//5*X*Y-1)%5==0:
                        survivors.append((a,b,X,Y))
                    Y*=q*q
                X*=p*p
    assert tested==185 and not survivors
    print("Paired 7,13 sharpened CRT",tested,survivors)
if __name__=="__main__":
    verify()
