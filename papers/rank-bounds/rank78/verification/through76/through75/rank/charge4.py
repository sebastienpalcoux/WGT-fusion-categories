"""Call after narrow4, rank4full. Extra mixed obligations."""
import narrow4
import rank4patch

def newlow(x):
    q=rank4patch.mixedfour(x)
    if q:
        assert x.edges=={6,2*q} and x.low[0] in (2,3) and not x.exact
        z=list(x.row)
        z[x.start+1]=max(x.low[1],({5:(32,39),7:(29,24)})[q][x.low[0]-2])
        return tuple(z)
    return narrow4.newlow(x)

