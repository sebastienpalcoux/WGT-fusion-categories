"""Replay the frozen rank-78 enumeration with four direct exclusions.

The published case and job numbers stay unchanged. Four jobs have no
C++ stages because sq:h7q78(2) already proves the entire profile.
All other jobs use the original stage driver and the original search.
"""
from pathlib import Path
from collections import Counter
from hashlib import sha256
from contextlib import nullcontext
import argparse,os,sys,time

if not __debug__:raise RuntimeError('Enable Python assertions')
HERE=Path(__file__).resolve().parent
TARGETS={1879:3066,1880:3067,2003:3272,2004:3273}
DIGEST='2f118ec44cf88e266b8f535b4ef747308eea9f9fffb6c51e8e648cf0db34d07a'

def profiles():
    for i,(k,p) in enumerate(TARGETS.items()):
        yield k,p,(78,6,6,2,3,5,7,11,13,*( (0,) if i<2 else (1,6) ),
             0,0,1,2,0,1,1,*( (17,3) if i%2==0 else (7,11) ),1,1,3,1,1,1,1,2,2,1,0)

def separate(cases,show=True):
    cases=list(cases)
    assert len(cases)==2665 and all(i==k for i,(k,_) in enumerate(cases))
    text=''.join(str(k)+' '+repr(x)+'\n' for k,x in cases)
    assert sha256(text.encode('ascii')).hexdigest()==DIGEST
    dropped={}
    for k,p,want in profiles():
        assert cases[k]==(k,want)
        dropped[k]=want
    # Check both directions of the predicate, not just the four IDs.
    def matches(t):
        r,m,k,*body=t
        primes=tuple(body[:k])
        if (r,m,k,primes)!=(78,6,6,(2,3,5,7,11,13)):return False
        n=body[k]
        E=tuple(body[k+1:k+1+n])
        i=k+1+n
        return (E in ((),(6,)) and tuple(body[i:i+k])==(0,0,1,2,0,1)
                and body[i+k]==1 and min(body[i+k+1:i+k+3])>=2 and body[i+k+5]>=3)
    assert dropped=={k:row for k,row in cases if matches(row)}
    remaining=[(k,row) for k,row in cases if k not in dropped]
    assert len(remaining)==2661
    assert Counter(row[2] for k,row in remaining)=={4:509,5:1266,6:853,7:33}
    if show:
        print('Additional exclusion sq:h7q78 profiles',*TARGETS.values(),'jobs',*TARGETS)
        print('Remaining jobs by number of distinct primes',sorted(Counter(row[2] for _,row in remaining).items()),flush=True)
    return remaining

def verify_mapping(rows,cases):
    assert len(rows)==4196
    for k,p,want in profiles():assert rows[p]==want and cases[k]==(k,want)

def install(census,progress=None):
    original=census.replay
    initial=census.late79.separate
    def assign(rows):
        groups,cases=initial(rows)
        verify_mapping(rows,cases)
        assert not set(TARGETS.values()).intersection(i for t in groups.values() for i in t)
        return groups,cases
    census.late79.separate=assign
    def replay(cases):
        from check71179 import verify
        verify()
        selected=separate(cases)
        original(selected)
    census.replay=replay
    if progress is not None:
        sweep=census.sweep
        start=time.monotonic()
        def report(exe,cases,cutoff,old,pending):
            assert len(cases)==1
            k=cases[0][0]
            print('Begin',k,cutoff,old,file=progress,flush=True)
            todo,nodes=sweep(exe,cases,cutoff,old,pending)
            print('End',k,cutoff,nodes,len(todo.get(k,())),round(time.monotonic()-start,3),
                  file=progress,flush=True)
            return todo,nodes
        census.sweep=report

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--ubsan', action='store_true')
    ap.add_argument('--check-only', action='store_true',help='run the profile and arithmetic checks only')
    ap.add_argument('--progress-file',type=Path,help='new file for progress messages, never read as input')
    ap.add_argument('--rank',type=Path,default=HERE.parent/'rank',help=argparse.SUPPRESS)
    args=ap.parse_args()
    sys.argv=sys.argv[:1]
    sys.path.insert(0,str(args.rank.resolve()))
    if args.ubsan:os.environ['RANK_SANITIZE']='1'
    import census
    if args.ubsan:census.FLAGS=('-O2','-fsanitize=undefined','-fno-sanitize-recover=all')
    with (args.progress_file.open('x') if args.progress_file else nullcontext()) as progress:
        if args.check_only:
            def account_only(remainder):
                assert [key for key,_ in remainder]==[i for i in range(2665) if i not in TARGETS]
                print('Coverage test only. The other 2661 jobs still need a full replay.')
            census.replay=account_only
        install(census,progress)
        if args.check_only:
            _,cases=census.late79.separate(list(census.jobs()))
            census.replay(cases)
        else:census.main()

if __name__=='__main__':main()
