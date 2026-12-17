from degrees import *

def generate():
    seen=set()
    for x,h in principal():
        for a in permutations(x[1:]):
            for b in (h,-h):
                y=(1,)+a+(4*b,)
                if y in seen:continue
                seen.add(y)
                yield y

def write():
    S=Counter()
    with open('principal.in','w')as f:
        for y in generate():
            print(*y,file=f)
            S[tuple(sum((1<<i) for i,v in enumerate(y)if v%p)for p in P)]+=1
    print(len(S),sum(S.values()))
    assert sum(S.values())==990

if __name__=='__main__':write()
