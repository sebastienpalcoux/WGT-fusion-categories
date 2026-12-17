"""Verify the ternary neutral orbit bound."""
def rows(n,prefix=(),room=35):
    i=len(prefix)
    if 2*i>n:
        v=prefix+tuple(prefix[n-j] for j in range(i,n))
        if sum(v)**2+n<=36:
            yield v
        return
    for x in (-5,-2,1,4):
        cost=x*x*(1 if 2*i in (0,n) else 2)
        if cost<=room:
            yield from rows(n,prefix+(x,),room-cost)
for n in range(13,21):
    for v in rows(n):
        b=6
        for _ in range(3):
            v=[sum(x*y for x,y in zip(v,v[j:]+v[:j])) for j in range(n)]
            b=b*b
            if v[0]>b:
                break
        else:
            raise AssertionError
print("No admissible circulant length 13 through 20.")
