"""Rank 78. Mixed five and seven on four primes."""

def exclusion(x):
    m,S,J=x.m,tuple(x.S),x.J
    if (S not in ((2,3,5,7),(2,3,5,11)) or min(x.low[:2])<2
            or m>3):
        return None
    if m==2 and S[-1]==7 and J=={5:1} and x.neighbours(7)=={2} and x.low[3]>=2:
        return 'mix72579'
    if 10 not in x.edges:return None
    if J=={7:1}:
        return 'mix4low79'
    if m==3 and (J=={11:1} or
                 (7 in x.sparse and x.low[2]>=2 and x.low[3]>=3)):
        return 'mix4s79'
    return None
