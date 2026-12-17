from itertools import product
D={(-2)**i*(-5)**j for i in range(7) for j in range(4) if i+j}
odd=set()
for a in (4,-8,16):
    R=set()
    for f,b,c in product(D,repeat=3):
        t=b+c-f
        if t not in D or 2*(b+c)%f or (f-c)%(3*b) or (f-b)%(3*c):
            continue
        if t%2 and ((f==-5 and (2*t//f)%5==0) or
                    (b==-5 and (f-c)//b%5==1)):
            odd.add((f,tuple(sorted((b,c)))))
        if a in (f,b,c) and t%5==0 and t%(2*a):
            R.add((f,tuple(sorted((b,c))),t))
    assert R=={(a,tuple(sorted((a,a*x))),a*x) for x in (-5,25,-125)}
assert odd=={(-5,tuple(sorted((-5,x)))) for x in (25,-125)}
print('Odd list and three marked lists verified.')
