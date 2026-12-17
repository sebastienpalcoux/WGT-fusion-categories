"""Complete the two remaining matrix tests for the positive dyadic principal block."""
from base import F, dot, mul
from inputs import D

def check():
    options = D + [-i for i in D]
    assert not open("moving.allmask").read().strip()
    nmat = ncand = npossible = nfinal = 0
    for line in open("fixed.allmask"):
        a,n,*row = map(int,line.split())
        nmat += 1
        assert a == 3 and n == 5 and row[:n] == [1]*n
        Q = [row[n+i*n:n+(i+1)*n] for i in range(n)]
        Q2 = mul(Q,Q)
        assert all(sum(x*x for x in r[:3]) <= 12 for r in Q[3:])
        count,*lists = row[n+n*n:]
        assert len(lists)==5*count
        for j in range(count):
            x = lists[5*j:5*j+4]
            h = lists[5*j+4]//4
            t = [dot(x,fi)//4 for fi in zip(*F)]
            ncand += 1
            for u in options:
                for v in options:
                    y=t+[u,v]
                    if any(dot(r,y)!=16*b for r,b in zip(Q2,y)):
                        continue
                    npossible += 1
                    assert sorted(x)==[-441,-175,-105,1] and h==-15 and v==75
                    assert dot(Q[4],y)==36-2*u
                    if dot(Q[4],y)%v:
                        continue
                    nfinal += 1
    print("Matrices, degree lists, extensions, survivors",nmat,ncand,npossible,nfinal)
    assert (nmat,ncand,npossible,nfinal)==(2,18,80,0)

if __name__=="__main__":
    check()
