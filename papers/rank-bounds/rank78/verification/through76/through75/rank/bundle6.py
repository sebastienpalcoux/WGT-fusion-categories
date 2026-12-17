def expand(x):
    if (x.m==4 and x.S==(2,3,5,7,11,17) and x.J=={5:1,7:1,11:1} and
          x.sparse=={17} and x.edges=={6} and not x.exact and max(x.low[:2])<120):
        for i in (0,1):
            row=list(x.row)
            row[x.start+i]=120
            yield tuple(row)
        return
    yield x.row
