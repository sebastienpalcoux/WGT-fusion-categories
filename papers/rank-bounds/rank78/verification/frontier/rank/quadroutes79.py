"""Direct exclusions on four primes with four fours at actual rank 78."""
def theorem(x):
    if len(x.S)!=4 or x.m!=4:
        return
    if x.S in ((2,5,7,11),(2,5,7,13)) and x.edges=={10} and x.J=={7:1,x.S[-1]:1}:
        return 'quadpair79'
    if x.S[:3]!=(2,3,5):
        return
    p=x.S[3]
    if p==7:
        if (x.J.get(7)==1 and 30 in x.edges) or (x.J.get(5)==1 and 14 in x.edges):
            return 'quad79mixed'
        if x.J.get(7)==1 and 10 in x.edges:
            return 'quad79mix'
        if 7 in x.sparse and 10 in x.edges:
            return 'quad79five'
    if p in (11,13) and x.J.get(p)==1 and 10 in x.edges:
        return 'quad79five'

