"""Compare native and GMP replays under a second choice of cutoffs."""
from collections import defaultdict
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import io, subprocess, sys

assert __debug__
rank=Path(sys.argv[1]).resolve() if len(sys.argv)==2 else Path(__file__).resolve().parents[1]/'rank'
sys.path.insert(0,str(rank))
import census

def execute(path,key,row,K,last,pending):
    # A separate writer and parser, with the full list of open prefixes.
    text=' '.join(map(str,(key,*row)))+'\n'
    if last:
        text+=str(len(pending))+'\n'+''.join(line+'\n' for line in pending)
    return subprocess.check_output([str(path),str(K),str(last),'prefixes'],input=text.encode())

def permits_native(row,K):
    _,_,k,*parts=row
    p=parts[:k]
    a=k+1+parts[k]
    j=parts[a:a+k]
    L=1
    for r,v in zip(p,j):
        n=r
        if v==0:
            # Reserve at least r^3 even when it exceeds the cutoff.
            n=r**3
            while n*r<=K:
                n*=r
        L*=n
    assert (L.bit_length()<=59)==(not census.needs_wide(row,K))
    return K<=30000000 and L.bit_length()<=59

with redirect_stdout(io.StringIO()):
    groups,rows=census.late77.separate(list(census.jobs()))
assert len(rows)==2108
by=defaultdict(list)
for key,row in rows:
    by[(row[2],row[1])].append(key)
assert len(by)==20
selected=sorted({k for family in by.values() for k in (family[0],family[-1])})
# Shared child, six-fours digit constraint, strong simultaneous exponents,
# four-fours dyadic bounds, and two-fours mixed charges.
for extra in (1548,498,706,715,1651):
    assert extra not in selected
    selected.append(extra)

with TemporaryDirectory() as directory:
    fast,wide=(Path(directory)/name for name in ('fast','wide'))
    compiler=['g++','-std=c++17','-O3',str(rank/'search.cpp')]
    subprocess.run(compiler+['-o',str(fast)],check=True)
    subprocess.run(compiler+['-DWIDE','-lgmpxx','-lgmp','-o',str(wide)],check=True)
    compared=stages=nodes=intervals=dual=0
    digest=sha256()
    print('Cutoffs 577 15439 173299 1456123 8834407 97814321 300000000')
    print('job k m last nodes intermediate_prefixes native_comparisons')
    for key in selected:
        i,row=rows[key]
        assert key==i
        last=n=b=checks=0
        branches=[]
        for K in (577,15439,173299,1456123,8834407,97814321,300000000):
            out=execute(wide,key,row,K,last,branches)
            digest.update(out)
            stages+=1
            lines=out.decode('ascii').splitlines()
            number,visited,leaves,remaining=map(int,lines.pop().split())
            assert number==key and visited>=0 and leaves==0 and remaining==len(lines)
            if permits_native(row,K):
                assert execute(fast,key,row,K,last,branches)==out
                checks+=1
                dual+=visited
            branches=[]
            for line in lines:
                tag,k,suffix=line.split(' ',2)
                assert tag=='P' and int(k)==key
                branches.append(suffix)
            assert len(set(branches))==len(branches)
            n+=visited
            b+=remaining
            last=K
            if remaining==0:
                break
        assert not branches
        print(key,row[2],row[1],last,n,b,checks,flush=True)
        nodes+=n
        intervals+=b
        compared+=checks
    print('All',len(selected),'jobs closed.',stages,'GMP stages.',nodes,'nodes.',intervals,'intermediate prefixes.')
    print('Identical native outputs in',compared,'stages covering',dual,'nodes.')
    print('Combined SHA256',digest.hexdigest())
