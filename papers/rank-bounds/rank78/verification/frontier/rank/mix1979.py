"""Extend the three-term test at seven to a packet of index one at nineteen."""
if not __debug__: raise RuntimeError("Enable assertions")
from mixtriple77 import stage, PERIODS, modulus, trace, exact, moments

def verify():
    P=(2,3,5)
    Q=(19,)
    for j in (1,2):
        prev=None
        counts=[]
        for n in PERIODS:
            prev=stage(P,Q,j,n,prev)
            counts.append(len(prev[1]))
        H=modulus(P,n)[1]
        totals=[0,0,0,0]
        for row in sorted(prev[1]):
            if not all(trace(P,Q,j,row,H,i) for i in range(3)):
                continue
            totals[0]+=1
            first=exact(P,row[0],H)
            if first is None:
                assert all(exact(P,z,H) is not None for z in row)
            elif any(exact(P,z,H) is None for z in row):
                # Three effective orbits, moving orbit first (or a singleton).
                # Hence 7*j*M < (j*first)^3, so every exponent is below 50.
                assert (j*first)**3 < 7*j*2**50 and n>50
                if any(e>=50 for z in row for e in z[:3]):
                    continue
            D=tuple(exact(P,z,(50,50,50)) for z in row)
            assert None not in D
            totals[1]+=1
            for length,B,R in moments(Q,j,D):
                totals[length]+=1
                if length==3:
                    print("before congruences",j,D,B,R)
                    assert R and R//B<=28
                    assert all((j*b-sig)%7 or (7*b//19-sig)%19
                               for b in range(B,R+1,B) if not R%b and b%7
                               for sig in (-1,1))
        print("packets",Q,"j",j,"lifts",counts,"final",totals)
    print("survivors 0")

if __name__=="__main__":
    verify()
