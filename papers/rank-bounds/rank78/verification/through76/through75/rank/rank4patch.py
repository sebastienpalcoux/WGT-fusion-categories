"""Additional rank75 m4 profile changes. Input Profile(row), late76.py."""
def mixedfour(x):
    if x.m!=4 or x.S!=(2,3,5,7):return
    if x.J=={7:1} and 10 in x.edges:return 5
    if x.J=={5:1} and x.neighbours(7)=={2}:return 7

def extra(x):
    if x.m!=4:return
    if x.S==(2,3,5,11) and x.J=={11:1} and 10 in x.edges:
        return 'mix51176'
    if x.S==(2,3,5,7,11) and x.J in ({7:1,11:2},{7:2,11:2}) and x.neighbours(5)=={2}:
        return 'mixdouble76'
    if x.S==(2,3,5,7,13) and x.J in ({7:1,13:1},{7:2,13:1}) and x.neighbours(5)=={2}:
        return 'mix71376'
    if x.S==(2,3,5,7,11) and x.J in ({7:1,11:1},{7:2,11:1}) and x.edges=={6,10,15}:
        return 'triple571176'
    if mixedfour(x) and (6 not in x.edges or 15 in x.edges):
        return 'mixedfour76'

def expand(x):
    q=mixedfour(x)
    if q:
        assert not x.exact and x.low[0]==2
        z=list(x.row)
        i=x.start+x.S.index(q)
        z[i]=max(3,z[i])
        for a in (2,3):
            z[x.start]=a
            yield tuple(z)
    else:yield x.row

