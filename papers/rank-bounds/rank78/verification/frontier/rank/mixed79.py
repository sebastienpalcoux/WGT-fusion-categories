"""Mixed support exclusions through rank 78, with labels sq:<result>."""

def exclusion(x):
    S,J,m=tuple(x.S),x.J,x.m
    if S[:4]!=(2,3,5,7) or min(x.low[:2])<2:
        return None
    if J.get(7)==2:
        if S[4:] in ((11,),(13,),(17,),(11,13)) and all(p in J for p in S[4:]):
            return 'mixtriple77'
        if S[4:]==(19,) and J.get(19)==1:
            return 'mix1979'
    if x.neighbours(5)=={2} and m==4 and S[4:] in ((17,),(11,13)) and J=={q:1 for q in S[3:]}:
        return 'mixmore79'
    if m not in (1,2,3,4) or S[4:] not in ((11,),(13,)):
        return None
    q=S[4]
    if x.neighbours(5)=={2} and J=={7:1,q:1}:
        return 'mixsmall79' if m<=2 else 'mix71179'
    if m<3:
        return None
    if x.neighbours(5)=={2}:
        if J=={7:1,11:2}:
            return 'mix71179'
        if ((q in x.sparse and J.get(7) in (1,2)) or
            (m==4 and q==11 and 7 in x.sparse and J.get(11)==1)):
            return 'mixsparse79'
    if x.neighbours(5)=={2,3}:
        if J=={7:1,q:1} or (q==11 and q in x.sparse and J.get(7)==2):
            return 'mixboth79'
    if x.neighbours(7)=={2} and J.get(5)==1:
        if J.get(q)==1 and (m==4 or (q==11 and 6 in x.edges)):
            return 'mixseven79'
        if m==4 and q==11 and 6 in x.edges and (J.get(11)==2 or 11 in x.sparse):
            return 'mixseven79'
    return None
