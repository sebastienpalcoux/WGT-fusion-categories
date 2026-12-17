"""Check the three certificates for the full fifth-twist coset."""
A = [
 (0,1,5,-5,1,0,0,0,0), (0,2,1,-1,-5,0,0,0,0),
 (0,3,1,1,5,0,0,0,0), (0,4,5,5,-1,0,0,0,0)]
B = [
 (0,1,13,-14,4,6,-8,4,-4), (0,2,5,-3,-20,1,0,3,-6),
 (0,3,4,4,18,1,-1,4,-7), (0,4,11,18,-6,0,0,2,-3),
 (2,0,17,14,-2,0,0,0,0), (2,2,17,-18,3,0,0,0,0),
 (2,3,4,-4,-12,0,0,0,0), (2,4,3,2,17,0,0,0,0)]
C = [
 (0,1,34,-28,12,0,-4,-8,-2), (0,2,3,-6,-23,3,-5,0,0),
 (0,3,6,0,43,0,0,0,12), (0,4,48,38,2,0,-6,0,-1),
 (1,0,49,31,-1,7,-15,0,0), (1,3,4,-3,-25,-3,-3,0,-6)]
def extend(L):
    for row in L:
        r,x,w,u,v,*y = row
        yield row
        if L == A:
            for t in (1,2):
                yield (t,x,w,u,v,*y)
        if L == B and r == 0:
            yield (1,x,w,u,v,*[-t for t in y])
        if L == C:
            yield (2-r,(2-x)%5,w,-u,-v,*[-t for t in y])
def check(M,f,L):
    table = {(r,x):row for r,x,*row in extend(L)}
    assert set(table)=={(r,x) for r in range(3) for x in range(5) if x!=f[r]}
    def values(v,g,a,j):
        w,s,t,p,q,y,z=table[v]
        if g==2:
            w,s,p,q=M-w,t,y,z
        assert w>0
        j=(j+2)%5-2
        b=4*w if abs(j)<2 else -6*w+2*j*s
        if a:
            b=-b//2+4*(3-2*a)*(-2*(p+q),p,q)[abs(j)]
        return 4*w,b
    ext=[];pair=[]
    for r,x in table:
        v=(r,x)
        for g in (1,2):
            for a in range(3):
                for j in range(5):
                    w,b=values(v,g,a,j)
                    ext.append(6*w-abs(b))
                    if a==0 and j in (0,1,4):
                        assert b==w
                        continue
                    u=((r+2*a)%3,(x+2*g*j)%5)
                    if u in table and u>v:
                        W,B=values(u,g,-a%3,-j%5)
                        pair.append(w+W-abs(b+B))
    print(f, len(ext), min(ext),len(pair),min(pair))
    assert min(ext+pair)>0
if __name__=='__main__':
    assert __debug__
    check(6,(0,0,0),A)
    check(20,(0,0,1),B)
    check(50,(0,1,2),C)

