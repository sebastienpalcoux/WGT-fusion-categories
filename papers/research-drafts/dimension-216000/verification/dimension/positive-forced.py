from itertools import product

alphabet = {x if x%3==1 else -x for x in
            (2**i * 5**j for i in range(6) for j in range(4) if i+j)}
units = sorted(t for t in alphabet if t%5)
good = set()
for u,v,w in product(units,repeat=3):
    if 2*(v+w)%u or (u-w)%(3*v) or (u-v)%(3*w): continue
    c = v+w-u
    if c not in alphabet or c%32==0: continue
    for marked in ((1,1,0),(0,1,1)):
        a = (u,v,w)
        if any(m and x not in (4,-8) for x,m in zip(a,marked)): continue
        if any(not m and x%32==0 for x,m in zip(a,marked)): continue
        r = ((2*v+2*w-u)//u,(u-w)//v,(u-v)//w)
        if any(m and t%2==0 for m,t in zip(marked,r)):continue
        if marked==(0,1,1) and v>w:continue
        n = (1,2,2)
        # b gives signed entries of K e_0 in units of 4
        val = [range(-5,6,2) if x==4 else (-6,-2,2,6) for x in a]
        for b in product(*(V if m else (0,) for m,V in zip(marked,val))):
            if 16*sum(y*y*k for y,k in zip(b,n))>623:continue
            y,z,t = b
            if ((y+2*z) if marked[0] else (z-t))%5:continue
            if any(4*s%(x&-x) for x,s in zip((u,v,w,c),
                    (y+2*z+2*t,y+2*z-t,y-z+2*t,y-z-t))):continue
            good.add((a,c,marked,b))
for row in sorted(good): print(*row)
