"""Family exclusions and revised exponent ranges through rank 75."""
import four_more, charge4, sparse76
from bundle6 import expand as expand_bundle


def extra(x):
    m,S,J,P,E=x.m,x.S,x.J,x.sparse,x.edges
    if m==4:
        if S==(2,3,5,7) and 7 in P and E=={6,10}:
            return 'sparse472'
        if S==(2,3,5,7,11):
            if J.get(7) in (1,2) and 11 in P and E=={6,10}:
                return 'mixsparse476'
            if J=={5:1,11:1} and E=={6,14}:
                return 'mixed754'
        if S==(2,3,5,7) and J=={7:1} and 10 in E:
            return 'mixedfourfinish76' if E=={6,10} else 'mixedfour76'
        return four_more.extra(x)
    if m!=6:
        return
    if (S==(2,3,5,7,17) and J.get(7) in (1,2) and J.get(17)==1 and P=={5}
         and (x.low[0]>=17 or x.low[1]>=11)):
        return 'packets517'
    if S==(2,3,5,7,13) and J.get(7) and J.get(13):
        if 5 in P:
            return 'odd71376'
        if 10 in E and J=={7:1,13:1}:
            return 'mixedshape76'
    if 10 in E:
        if J.get(7) in (1,2) and (
            (len(S)==5 and S[:4]==(2,3,5,7) and S[-1] in (11,13,17) and P=={S[-1]}) or
            (S==(2,3,5,7,11,13) and J.get(11)==J.get(13)==1)):
            return 'mixsparse76'
        if ((S==(2,3,5,7,11) and J.get(11)==1 and 7 in P)
          or (S==(2,3,5,7,19) and J.get(7) in (1,2) and J.get(19)==1)
          or (S==(2,3,5,11,13) and J.get(11)==J.get(13)==1)):
            return 'mixhub76'
    if ((S[-1]==11 and 11 in P) or (S[-1]==13 and J.get(13)==1)):
        if ((S[:-1]==(2,3,5) and x.neighbours(5)=={2} and x.low[2]>=2)
           or (S[:-1]==(2,3,5,7) and J.get(5)==1 and x.neighbours(7)=={2})):
            return 'mixother76'


def refine(x,Profile):
    if x.m==4:
        def children():
            for row in four_more.expand(x):
                yield from expand_bundle(Profile(charge4.newlow(Profile(row))))
        return children()
    return sparse76.split(x)
