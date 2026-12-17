"""Extra m4 phase-independent conditions, applied after rank4full."""
def newlow(x):
    if (x.m==4 and x.S==(2,3,7,11,13) and x.J=={7:1,11:1,13:1}
        and x.edges=={6} and not x.exact):
        z=list(x.row)
        if x.low[0]>=17:z[x.start]=max(x.low[0],26)
        if x.low[1]>=11:z[x.start+1]=max(x.low[1],25)
        return tuple(z)
    return x.row

