"""Mixed-support exclusions in the rank-76 search."""


def exclusion(x):
    S,J,m=tuple(x.S),x.J,x.m
    if S[:4]!=(2,3,5,7) or min(x.low[:2])<2:
        return None
    if J.get(7)==2 and S[4:] in ((11,),(13,),(17,),(11,13)) and all(p in J for p in S[4:]):
        return "mixtriple77"
    if m!=4 or S[4:] not in ((11,),(13,)):
        return None
    q=S[4]
    if x.neighbours(7)=={2} and J=={5:1,q:1}:
        return "mixseven77"
    if 7 not in J:
        return None
    if x.neighbours(5)=={2}:
        if q in x.sparse:
            return "mixsparse77"
        if J=={7:1,11:2}:
            return "mixdouble77"
        if J=={7:1,11:1}:
            return "mix711first77"
        if J=={7:1,13:1}:
            return "mix71377"
    if J=={7:1,11:1} and {6,10,15}<=x.edges:
        return "mixdouble77"
    return None
