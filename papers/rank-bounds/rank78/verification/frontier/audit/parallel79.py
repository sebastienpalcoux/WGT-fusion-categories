"""Optional parallel replay of the final square-dimension calculation.

Run python3 -B parallel79.py --workers 4 from verification/audit.
Use --ubsan for the sanitized pass. --test compares a small sample with
the serial replay. All subprocess inputs and outputs are private temporary
files. This driver always computes fresh, without checkpoints.
"""
import argparse
import ast
from concurrent.futures import ThreadPoolExecutor,as_completed
from contextlib import redirect_stdout
from hashlib import sha256
import io
import os
from pathlib import Path
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError('Enable assertions')
base=Path(__file__).resolve().parent
# In the review package all three supporting scripts are alongside this file.
# A working tree can keep the frozen calculation in cert79revised.
tree=(base.parent/'supplement').is_dir()
if tree:sys.path.insert(0,str(base.parent/'supplement'))
default_rank=base.parent/('cert79revised' if tree else 'rank')
sample=(base/'final'if tree else base)/'jobs.txt'
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--workers',type=int,required=True)
parser.add_argument('--ubsan',action='store_true')
parser.add_argument('--test',action='store_true',help='compare a sample only')
parser.add_argument('--progress',action='store_true',help='report progress on standard error')
parser.add_argument('--rank',type=Path,default=default_rank,help=argparse.SUPPRESS)
parser.add_argument('--sample-table',type=Path,default=sample,help=argparse.SUPPRESS)
args=parser.parse_args()
if args.workers<1:parser.error('Provide a positive worker count')
sys.argv=sys.argv[:1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(args.rank.resolve()))
if args.ubsan:os.environ['RANK_SANITIZE']='1'
import census, direct79
if args.ubsan:
    census.FLAGS=('-O2','-fsanitize=undefined','-fno-sanitize-recover=all')
assert census.RANK==78

cuts={True:(300,8000,45000,350000,3000000,30000000,300000000),
      False:(3000,28000,80000,350000,3000000,30000000,300000000)}

def visit(key,row,fast,wide):
    pending={}
    previous=0
    stages=[]
    for K in cuts[row[2]>=6]:
        big=K>30000000 or census.needs_wide(row,K)
        # Calling the original sweep keeps its independent prefix parser,
        # complete-leaf assertion and fresh pair of TemporaryFile objects.
        pending,nodes=census.sweep(wide if big else fast,[(key,row)],K,previous,pending)
        assert not pending or set(pending)=={key}
        stages.append((K,int(big),nodes,len(pending.get(key,()))))
        if not pending:return key,stages
        previous=K
    raise AssertionError(('open intervals',key,row,stages,pending))

def replay(cases):
    cases=list(cases)
    if not args.test:
        assert len(cases)==2661 and [i for i,x in cases]==[i for i in range(2665) if i not in direct79.TARGETS]
    groups={key:row[2]>=6 for key,row in cases}
    assert len(groups)==len(cases)>0
    with tempfile.TemporaryDirectory() as tmp:
        fast,wide=(Path(tmp)/s for s in ('search','wide'))
        cmd=['g++','-std=c++17',*census.FLAGS,str(census.HERE/'search.cpp')]
        subprocess.run(cmd+['-o',str(fast)],check=True)
        subprocess.run(cmd+['-DWIDE','-lgmpxx','-lgmp','-o',str(wide)],check=True)
        results={}
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            jobs={pool.submit(visit,key,row,fast,wide):key for key,row in cases}
            try:
                for task in as_completed(jobs):
                    key,stages=task.result()
                    assert jobs[task]==key and key not in results
                    assert stages[-1][3]==0 and all(t[3] for t in stages[:-1])
                    assert tuple(t[0] for t in stages)==cuts[groups[key]][:len(stages)]
                    results[key]=stages
                    if args.progress and (len(results)%25==0 or len(results)==len(groups)):
                        print('Closed',len(results),'of',len(groups),file=sys.stderr,flush=True)
            except BaseException:
                for task in jobs:task.cancel()
                raise
    assert set(results)==set(groups)
    for large in (True,False):
        totals={}
        for key in groups:
            if groups[key]!=large:continue
            for K,big,nodes,remaining in results[key]:
                values=totals.setdefault(K,[0]*5)
                for i,t in enumerate((1,big,nodes,remaining,int(remaining>0))):values[i]+=t
        n=sum(g==large for g in groups.values())
        for cutoff,(jobs_done,wide_jobs,visits,intervals,again) in sorted(totals.items()):
            assert n==jobs_done
            n=again
            print(f'cutoff {cutoff:9d}   jobs {jobs_done:5d}   GMP {wide_jobs:3d}'
                  f'   nodes {visits:10d}   intervals {intervals:9d}'
                  f'   rerun {again:4d}', flush=True)
        assert n==0

def test():
    selection={0,1,2,3,6,7,9,30,31,32,33,1763,1764,1766,1771,1772,1775,1779,2660,2664}
    from check71179 import verify
    verify()
    full=[]
    for line in args.sample_table.read_text().splitlines():
        key,row=line.split(' ',1)
        full.append((int(key),ast.literal_eval(row)))
    keep=direct79.separate(full)
    # Include the four direct jobs in the original sample, then check the
    # policy removes exactly those jobs before serial or parallel replay.
    before=selection|set(direct79.TARGETS)
    cases=[(key,row) for key,row in keep if key in before]
    assert len(full)==2665 and len(keep)==2661 and len(before)==24
    assert len(cases)==len(selection) and set(k for k,x in cases)==selection
    def capture(fn):
        out=io.StringIO()
        with redirect_stdout(out):fn(cases)
        return out.getvalue()
    serial=capture(census.replay)
    parallel=capture(replay)
    assert serial==parallel,(serial,parallel)
    print('Sample only, serial and parallel transcripts agree for',len(cases),'jobs')
    print('Workers',args.workers,'sanitized',args.ubsan)
    print(serial,end='')
    print('Sample SHA256',sha256(serial.encode()).hexdigest())

if __name__=='__main__':
    if args.test:test()
    else:
        # Change the dispatcher in this interpreter only.
        census.replay=replay
        direct79.install(census)
        census.main()
