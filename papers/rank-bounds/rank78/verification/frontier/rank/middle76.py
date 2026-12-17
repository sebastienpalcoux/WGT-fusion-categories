"""All six H5 quartets and both residue signs, also for beta >= 3."""
from itertools import product

def verify(rows, codes):
    assert len(rows)==6
    primes=(5,11,13)
    pairs=[(a,b,s) for a,b,s in product(range(6,66),range(3,63),(-1,1))
           if all((2**a*3**b*(715//p)+s)%p==0 for p in primes)]
    assert len(pairs)==15 and all(s==1 and a%4==2 for a,b,s in pairs)
    assert all(pow(b,60,p)==1 for b in (2,3) for p in primes)
    bounds=[]
    for row in rows:
        coords=[codes[d] for d in row]
        assert sum(x==0 for x,y,c in coords)==1
        assert max(x for x,y,c in coords)>=5
        assert sum(c%13!=0 for x,y,c in coords)==1
        assert sum(c%11!=0 for x,y,c in coords)<=2
        for a,b,_ in pairs:
            # Entries below saturation must be exact, higher ones
            # are bounded from below using only residues.
            vals=sorted((715//c)*2**((a-x)%60 if x>=4 else a-x)
                        *3**((b-y)%60 if y>=3 else b-y) for x,y,c in coords)
            bounds.append(vals)
    minima=tuple(map(min,zip(*bounds)))
    assert minima==(47185920,70778880,136314880,3019898880)
    print('Packets 5,11,13 with beta >= 3   tests',len(bounds),
          'denominator bounds',*minima)

if __name__=='__main__':
    from five1113 import verify as lifted
    verify(*lifted())
