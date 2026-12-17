"""Mixed-support exclusions for rank at most 77."""


def exclusion(x):
    S,J,m=tuple(x.S),x.J,x.m
    if S[:4]!=(2,3,5,7) or min(x.low[:2])<2:
        return None
    if m<=3 and S==(2,3,5,7) and J=={7:1} and 10 in x.edges:
        return "mixedsmall78"
    if J.get(7)==2 and S[4:] in ((11,),(13,),(17,),(11,13)) and all(p in J for p in S[4:]):
        return "mixtriple77"
    if m in (2,3) and S[4:] in ((11,),(13,)):
        if x.neighbours(5)=={2} and J=={7:1,S[4]:1}:
            return "mixthree78"
        if m==3 and S[4]==11 and (
              x.neighbours(5)=={2} and J=={7:2} and 11 in x.sparse or
              x.neighbours(5)=={2,3} and J=={7:1,11:1} or
              x.neighbours(7)=={2} and J=={5:1,11:1} and 6 in x.edges):
            return "mixthree78"
    if m!=4:
        return None
    if (S[4:] in ((17,),(11,13)) and x.neighbours(5)=={2}
            and J=={q:1 for q in S[3:]}):
        return "mixmore78"
    if S[4:] not in ((11,),(13,)):
        return None
    q=S[4]
    if x.neighbours(7)=={2} and J=={5:1,q:1}:
        return "mixseven78"
    if 7 not in J:
        return None
    if x.neighbours(5)=={2}:
        if q in x.sparse:
            return "mixsparse78"
        if J=={7:1,11:1}:
            return "mix71178"
        if J=={7:1,11:2}:
            return "mixdouble78"
        if J=={7:1,13:1}:
            return "mix71378"
    if x.neighbours(5)=={2,3} and J=={7:1,11:1}:
        return "mixdouble78"
    return None
