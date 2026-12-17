from itertools import product,combinations_with_replacement as choose

def terms(d,p):
    for a in (d,-d):
        yield a,0
        if p: yield a,a%27

O = sorted(3**a*5**b for a,b in product(range(1,4),repeat=2))
for t in (2,4):
    D = set()
    for h,a,b in product((0,1),range(4),range(1,4)):
        if not h and (not a or b==3): continue
        c = 4 if b==3 else 4//t
        for d,p in terms(2**(h+1)*3**a*5**b,a<=1):
            D.add((c,d,p))
    B = 16//t-1
    S = [{(0,0)}]
    for i in range(1,B):
        S.append({(d+e,(p+r)%27) for c,d,p in D if c<=i
                  for e,r in S[i-c]})
    ans = [set(),set()]
    for f in range(1,B-4//t+1,2):
        for F in choose(O,f):
            L = [list(terms(d,d%9 and (d!=15 or F.count(d)>=5)))
                 for d in F]
            U = {(sum(d for d,p in z),sum(p for d,p in z)%27)
                 for z in product(*L)}
            for k in (1,-3):
                r = (16 if k==1 else 24)//t-k*k-f
                for j in range(r+1):
                    for d,p in S[j]:
                        for e,q in U:
                            if (k+p+q)%27: continue
                            for v in (-1080,1080):
                                n = k+d+e+216*(k==1)+v
                                if n%1728==0:
                                    ans[(n//1728)%2].add(F)
    print(t,len(ans[0]),len(ans[1]),len(ans[0]&ans[1]))

