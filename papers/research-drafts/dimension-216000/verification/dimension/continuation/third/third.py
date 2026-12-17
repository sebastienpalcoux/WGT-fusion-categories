"""Check the third shape at 72. The wrapper supplies the prior local lists."""
from collections import Counter
from itertools import product
from math import prod
from subprocess import run
import check_four
import exception
import odd
import saturated
import spectral


def compile_cpp(base):
    run(['g++','-std=c++17','-O3','-Wall','-Wextra',base+'.cpp','-o',base],
        check=True)


def regular():
    # Recreate the local list, including all signs modulo three allowed by
    # the normalization in status.cpp. The assertions below do not use a
    # sign choice for the original vector ell.
    compile_cpp('r16')
    compile_cpp('status')
    with open('rout1','w') as out:
        run(['./r16','1'],stdout=out,check=True)
    with open('shapes.dat','w') as out:
        run(['python3','shapelist.py'],stdout=out,check=True)
    with open('rout1') as inp, open('status.out','w') as out:
        run(['./status'],stdin=inp,stdout=out,check=True)
    spectral.zero_at_seven()
    run(['python3','partners.py'],check=True)
    tables=spectral.grouped()
    shapes=[None]+list(spectral.records())
    print('m5 m7 raw reduced p contacts J_zero_mod_35')
    for a,b,p,answer in [(1,3,5,(1226,1188,592,0)),
                         (3,1,7,(13252,13202,5842,2)),
                         (3,3,5,(10,2,0,0))]:
        assert not tables[a,b,0] and not tables[a,b,2]
        raw=tables[a,b,1]
        reduced=[r for r in raw if r[0] not in (14,16)]
        contacts=[r for r in reduced if r[1] & (1 if p==5 else 2)]
        zeros=0
        for row in contacts:
            k,_,_,cost,*_=row
            xp,_,i,A,n,*ell=row[10:]
            k0,n0,r,B=shapes[i]
            assert k0==k and n0==n and len(ell)==n
            assert all((A>>j)&1 for j in range(n) if r[j]%p)
            j_zero=all((sum(u*v for u,v in zip(t,ell))-4*x)%35==0
                       for t,x in zip(B,ell))
            assert j_zero==(xp==35)
            if j_zero:
                zeros+=1
                assert p==7 and k==1 and n==1 and cost==25
        print(a,b,len(raw),len(reduced),p,len(contacts),zeros)
        assert (len(raw),len(reduced),len(contacts),zeros)==answer


def exceptions():
    # The homogeneous ternary blocks meeting P and F. The list projected()
    # already imposes integrality on R and on all other orbits.
    count=Counter()
    for kind,h,Q,O,R,U in exception.projected():
        if any(abs(u)==4 for u in h):
            continue                       # degree 12 excluded
        outside=set(range(len(h)))-set(R)
        for I in exception.subsets([j for j in sorted(outside)
                                    if h[j]%8 in (2,4,6)]):
            pp,pf,fp,ff=(odd.residue(kind,h,Q,X,Y)
                         for X,Y in ((R,R),(R,I),(I,R),(I,I)))
            if (pp,pf,fp)!=(1,1,0) or ff<0:
                continue
            for p in (5,7):
                free={i for i in range(len(h)) if h[i]%p}
                if free.intersection(I):
                    count[p,'free']+=1
                    assert free.intersection(R)
                    assert all(U[i]==h[i] for i in free.intersection(I))
                if free.intersection(R) and free.intersection(outside):
                    count[p,'exceptions']+=1
                    assert all(h[i]%(35//p)==0 for i in outside)
    print('p exceptions free')
    for p,answer in [(5,(176,142)),(7,(160,130))]:
        values=count[p,'exceptions'],count[p,'free']
        print(p,*values)
        assert values==answer


def matrices():
    for m,n,*data in check_four.through_six():
        yield m,n,data[:n],[data[i:i+n] for i in range(n,n*n+n,n)]
    for _,delta,F,N,_ in saturated.matrices():
        h=len(F)
        B=[[x+2*(i==j) for j,x in enumerate(row)]+[2*f[i] for f in F]
           for i,row in enumerate(N)]
        B+=[[2*x for x in f]+[4*delta[i]*(i==j) for j in range(h)]
            for i,f in enumerate(F)]
        assert all(sum(B[i][t]*B[t][j] for t in range(8+h))
                   ==32*(i==j)+4*B[i][j] for i in range(8+h) for j in range(8+h))
        # Keep the first high position (the indicated member of S_p).
        masks=range(1,1<<h,2) if delta[0] else [(1<<h)-1]
        for mask in masks:
            ids=list(range(8))+[i+8 for i in range(h) if (mask>>i)&1]
            yield 8,len(ids),[1]*len(ids),[[B[i][j] for j in ids] for i in ids]


def last(blocks,lines):
    # Here x represents d_R, and r is half the signed degree.
    values=[i for i in range(-3675,3676) if abs(i)>3 and 3675%i==0]
    low=[a for a in values if a%3==0 or a%35==0]
    high=[2*a for a in values]
    total=low_count=high_count=solutions=0
    ids=set()
    for line in lines:
        k,p,A,Dp,Dq,sign,ok,*v=map(int,line.split())
        ids.add(k)
        m,n,w,B=blocks[k]
        assert m==4 and n==10 and w==[1]*10 and p==7
        assert A|Dp|Dq==(1<<n)-1 and sign in (1,2) and ok
        ell,x=v[:n],v[n:]
        assert len(x)==n and sum(y*y for y in ell)==20
        assert all(sum(B[i][t]*B[t][j] for t in range(n))==32*(i==j)+4*B[i][j]
                   for i in range(n) for j in range(n))
        assert all(i//2==j//2 or not B[i][j] for i in range(m,n) for j in range(m,n))

        def good(i,r):
            d=2*r
            if A>>i&1 and (d-sign*ell[i])%3:return False
            if x[i] and (d-x[i])%p:return False
            if Dp>>i&1 and d%5:return False
            if Dq>>i&1 and d%7:return False
            return True
        opts=[[r for r in (low if i<m else high) if good(i,r)] for i in range(n)]
        total+=prod(map(len,opts))

        def check(i,r):
            z32=sum(a*b for a,b in zip(B[i],r))-4*r[i]
            return z32%(32*r[i]//(1+(i>=m)))==0

        # The high rows have no high entries outside their own pair.
        for r0 in product(*opts[:m]):
            low_count+=1
            pieces=[]
            for j in range(m,n,2):
                pairs=[]
                for v0 in product(*opts[j:j+2]):
                    r=r0+(0,)*(j-m)+v0
                    if check(j,r) and check(j+1,r):
                        pairs.append(v0)
                if not pairs:break
                pieces.append(pairs)
            if len(pieces)==3:
                for t in product(*pieces):
                    r=r0+sum(t,())
                    high_count+=1
                    if all(check(i,r) for i in range(m)):
                        solutions+=1
    print('matrices records tuples lows pass_high pass_all')
    print(len(ids),len(lines),total,low_count,high_count,solutions)
    assert (len(ids),len(lines),total,low_count,high_count,solutions)==(
        1,384,1132462080,122880,12288,0)


def irregular():
    compile_cpp('third')
    blocks=list(matrices())
    small=sum(m<8 for m,n,w,B in blocks)
    print('through_six eight')
    print(small,len(blocks)-small)
    assert (small,len(blocks))==(1337,1668)
    data=''.join(' '.join(map(str,[k,m,n,*w,*sum(B,[])]))+'\n'
                 for k,(m,n,w,B) in enumerate(blocks))
    result=run(['./third'],input=data,capture_output=True,text=True,check=True)
    print(result.stderr,end='')
    assert result.stderr=="""matrices signed_sets vectors spectra partitions
1668 322880 162226500 935168 54034560
extra_negative_at_5 at_7 both
41026 11358 0
p contacts dual
5 88 0
7 1376 384
"""
    last(blocks,result.stdout.splitlines())


if __name__=='__main__':
    assert __debug__
    regular()
    exceptions()
    irregular()
