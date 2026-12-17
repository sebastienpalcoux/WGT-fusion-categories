"""Additional m4 changes after restore76.py, grouped against late76.Profile."""
import rank4patch as rp


def is711(x):
    return x.m==4 and x.S==(2,3,5,7,11) and x.J.get(7) in (1,2)

def transfer(x):
    return is711(x) and x.J.get(11)==1 and x.neighbours(5)=={2}

def extra(x):
    if is711(x) and x.J[7]==2:
        if 5 in x.sparse and x.J.get(11) in (1,2):return 'packetmix76'
        if transfer(x):return 'mixtrans76'
    return rp.extra(x)

def expand(x):
    if transfer(x):
        assert x.J[7]==1 and x.low[2]==1 and not x.exact
        # The first power at five is excluded by sq:first732.
        for a,b,g in [(22,2,3),(2,22,3),(3,11,3),(13,21,3)]:
            z=list(x.row)
            z[x.start:x.start+3]=a,b,g
            if a in (3,13):z[-1]=1
            yield tuple(z)
    else:yield from rp.expand(x)

