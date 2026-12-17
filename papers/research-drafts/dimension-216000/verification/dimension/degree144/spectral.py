from itertools import product
from math import gcd

def zero_at_seven():
    # Singleton test for S_7.
    for d in (20,40,80,100,200,400):
        for k,b,j in product(range(-2,9),range(-2,9),range(-6,7)):
            if k%3==0 or (b-k)%3 or (j-k*d)%3:continue
            if (k-3)**2+j*j>34 or (b-3)**2+j*j>36:continue
            det=(9-k)*(9-b)-j*j
            if det<0 or (3+k)*(3+b)<j*j:continue
            if (9-k-d*j)%7 or (d*(9-b)-j)%7:continue
            if ((9-k)-2*j*d+d*d*(9-b))%49:continue
            if det==0 and ((j+(9-k)*d)//gcd(j,9-k))%9:continue
            raise AssertionError((d,k,b,j))

if __name__=="__main__":
    zero_at_seven()
    print("no singleton S7")
