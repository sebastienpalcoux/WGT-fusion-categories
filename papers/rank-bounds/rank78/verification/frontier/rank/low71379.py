"""Two fours and sparse seven with packets at five and thirteen."""
from fractions import Fraction as F
from itertools import product

def applies(x):
    return (x.m==2 and x.S==(2,3,5,7,13) and x.J=={5:1,13:1}
        and x.sparse=={7} and x.edges=={6})

def split(x):
    if not applies(x) or x.exact:return
    v=list(x.row)
    v[x.start]=max(x.low[0],118)
    v[x.start+1]=max(x.low[1],26)
    return (tuple(v),)

def verify():
    from project78 import project
    w=F(1,64)
    c=lambda b:w-F(1,b*b)
    R=F(1,10**8)+F(2,16)+F(1,5)+F(1,13)+57*w-1
    T=13*c(49)+3*c(52)+2*(c(6)+c(52))+2*c(2**20)+4*(c(6)+c(3**11))
    assert R<19*c(49)+3*c(20) and R<F('.292549')<F('.2948')<T
    assert 4*(c(6)+c(3**11))<c(3**11)
    assert 96*(300000000//5)**4<2**118
    print('Allowance',R,'single threshold',T)
    assert project(((5,1),(13,1)),((7,1,1,9),),118,26)==((118,20,3),)
    M=2**118*3**20*65*343
    C=lambda d,p:(d+p//2)%p-p//2
    H=[]
    for i,j,q,t in product(range(119),range(21),(1,13),(1,7,49,343)):
        d=2**i*3**j*q*t
        if d**4<=25*M or abs(C(d,5))!=1 or C(d,343)**2>392:continue
        H.append(-d*C(d,5))
    H.sort()
    V=set(H)
    odds=[x for x in H if x%2]
    assert len(H)==2561 and odds==[15547571644059]
    x,=odds
    for i,y in enumerate(H):
        z0=1-x-y
        for z in H[i:]:
            t=z0-z
            if t<z:break
            assert t not in V
    print('Exponents (118,20,3), signed options',len(H),'odd',odds,'quartets 0')

def patch(s):
    def sub(a,b):
        nonlocal s
        assert s.count(a)==1
        s=s.replace(a,b)
    sub('bool joint78, lowjoint79;', 'bool joint78, lowjoint79, low71379;')
    sub('    lowbound79=0;', '''    low71379=lowjoint79 && m==2 && k==5 && p[4]==13 && j[4]==1 && sparse==8;
    if(low71379) {
        assert(!exjob && lows[0]>=118 && lows[1]>=26);
        stage4[0]=stage4[1]=2;rem4[0]=rem4[1]=0;
        mustsingle|=8;
    }
    lowbound79=0;''')
    sub('for(int i=(narrow5||short4?2:4);i<k;++i) if (mustsingle>>i & 1)',
        'for(int i=(narrow5||short4?2:(low71379?3:4));i<k;++i) if (mustsingle>>i & 1)')
    sub('        reserve(need57,20);','''        reserve(need57,20);
        if(low71379) reserve(6,300000001);''')
    return s

if __name__=='__main__':verify()
