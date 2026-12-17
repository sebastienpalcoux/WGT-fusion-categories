"""Check the singular minimum-one mixed cases."""
from degrees import *
from base import F,dot

U=(1,1,-1,-1)
V=(1,-1,1,-1)
W=(1,-1,-1,1)
def checkz(x,h,j,t,M):
    if not j:
        for i,s in enumerate((1,-1)):
            v=h+s*t
            if v%(2*x[i]):return False
            if (2*v-2*x[i])%M:return False
        return True
    pairs=[((h+a*j+b*t)*(-c),4*y)for a,b,c,y in zip(U,V,W,x)]
    pairs += [((y-h-a*j-b*t)*c,M)for a,b,c,y in zip(U,V,W,x)]
    return all((u-v)%gcd(q,r)==0 for u,q in pairs for v,r in pairs)
def degrees(p,M,hs):
    for c in combinations_with_replacement(signed,4):
        S=sum(c)
        H=[h for h in hs if S%(8*h)==0 and h%gcd(*c)==0 and (S-4*h)%M==0]
        if not H:continue
        if p!=3:
            possible=[j for j in c if j%(105//p)==0 and j%(p*p)]
            vals={sum(j*a for j,a in zip(possible,b))for b in product((0,1),repeat=len(possible))}
            H=[h for h in H if any((v-4*h)%(p*p if h%p==0 else p)==0 for v in vals)]
        if not H:continue
        for x in sorted(set(permutations(c))):
            if dot(W,x) or dot(V,x)%4:continue
            if x[0]>x[2] or x[0]+x[1]>x[2]+x[3]:continue
            a=dot(U,x);t=dot(V,x)//4
            if a%8:continue
            J=([0] if not a else [])+[y for v in all_odd if a%(8*v)==0 for y in (-v,v) if (a-4*y)%M==0]
            for h,j,s in product(H,J,(1,-1)):
                if (s*t-t)%M or not checkz(x,h,j,s*t,M):continue
                rows=[[2*s*v*w for w in V]+[4]+([4*b]if j else [])for v,b in zip(V,U)]
                rows.append([4]*4+[0]*(1+bool(j)))
                if j:rows.append([4*b for b in U]+[0,0])
                d=[2*y for y in x]+[4*h]+([4*j]if j else [])
                yield d,rows
def run():
    for p,M,H in tests:
        L=list(degrees(p,M,H))
        print(p,len(L))
        assert len(L)==(2 if p==3 else 0)
        C=Counter()
        for d,K in L:
            for I in transport(d,K,p):
                C[tuple(d[j]for j in I)]+=1
        print("Transports",sum(C.values()))
        assert not C
if __name__=='__main__':
    run()
