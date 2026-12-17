"""Reconcile every denominator stage with the terminal summary.

python3 -B stages79.py JOBS TRANSCRIPT TABLE [ORDINARY_PROGRESS UBSAN_PROGRESS]

Without progress logs, validate the published table. With two fresh
serial progress logs, reconstruct TABLE and check it if it already
exists. Elapsed times are the only discarded fields. No search module
is imported.
"""
from ast import literal_eval
from collections import Counter
from hashlib import sha256
from math import isfinite, prod
from pathlib import Path
import re,sys

if not __debug__:raise RuntimeError("Enable assertions")
schedules={
    True:(300,8000,45000,350000,3000000,30000000,300000000),
    False:(3000,28000,80000,350000,3000000,30000000,300000000)
}
heading='job\tcutoff\tGMP\tprevious_intervals\tnodes\tintervals\n'

def read_jobs(path):
    jobs={}
    for line in path.read_text().splitlines():
        key,body=line.split(' ',1)
        key=int(key)
        assert key not in jobs
        row=literal_eval(body)
        assert row[0]==78 and row[2] in (4,5,6,7)
        jobs[key]=row
    assert list(jobs)==[k for k in range(2665) if k not in (1879,1880,2003,2004)]
    assert Counter(row[2] for row in jobs.values())=={4:509,5:1266,6:853,7:33}
    return jobs

def uses_gmp(row,K):
    if K>30000000:return 1
    k=row[2]
    primes=row[3:3+k]
    start=k+4+row[3+k]
    index=row[start:start+k]
    # For this cutoff the exponent floor at two is below 30.
    powers=[p if j else max(p**a for a in range(3,30) if a==3 or p**a<=K)
            for p,j in zip(primes,index)]
    assert len(powers)==k
    return int(prod(powers)>=1<<59)

def read_progress(path,jobs):
    lines=iter(path.read_text().splitlines())
    prev_time=0
    for large,schedule in schedules.items():
        for key,row in jobs.items():
            if (row[2]>=6)!=large:continue
            old=pending=0
            for K in schedule:
                line=next(lines,None)
                assert line==f'Begin {key} {K} {old}', (key,K,line)
                line=next(lines,None)
                assert line,(key,K,'missing end record')
                end,i,k,n,left,t=line.split()
                assert (end,int(i),int(k))==('End',key,K)
                assert isfinite(float(t)) and prev_time<=float(t)
                prev_time=float(t)
                yield (key,K,uses_gmp(row,K),pending,int(n),int(left))
                pending=int(left)
                if pending==0:break
                old=K
            assert pending==0,(key,pending)
    assert next(lines,None) is None

def check(jobs,rows,transcript):
    it=iter(rows)
    totals=[]
    for large,schedule in schedules.items():
        block={}
        for key,row in jobs.items():
            if (row[2]>=6)!=large:continue
            pending=0
            for K in schedule:
                data=next(it,None)
                assert data is not None and len(data)==6,(key,K)
                assert data[:4]==(key,K,uses_gmp(row,K),pending),data
                nodes,pending=data[-2:]
                assert nodes>=0 and pending>=0
                sub=block.setdefault(K,[0]*5)
                for i,n in enumerate((1,data[2],nodes,pending,int(pending>0))):sub[i]+=n
                if pending==0:break
            assert pending==0,(key,pending)
        totals.extend((k,*block[k]) for k in sorted(block))
    assert next(it,None) is None
    shown=[]
    for line in transcript.splitlines():
        if not line.startswith('cutoff '):continue
        m=re.fullmatch(r'cutoff\s+(\d+)\s+jobs\s+(\d+)\s+GMP\s+(\d+)\s+nodes\s+(\d+)\s+intervals\s+(\d+)\s+rerun\s+(\d+)',line)
        assert m
        shown.append(tuple(map(int,m.groups())))
    assert shown==totals,(shown,totals)
    assert transcript.endswith('No square dimension at rank <= 78.\n')
    return totals

def main(paths):
    assert len(paths) in (3,5)
    manifest,log,table,*traces=paths
    jobs=read_jobs(manifest)
    if traces:
        assert not traces[0].samefile(traces[1])
        rows=list(read_progress(traces[0],jobs))
        other=list(read_progress(traces[1],jobs))
        assert len(rows)==len(other)
        for a,b in zip(rows,other):assert a==b,(a,b)
    else:
        header,*lines=table.read_text().splitlines()
        assert header+'\n'==heading
        rows=[tuple(map(int,line.split('\t'))) for line in lines]
    totals=check(jobs,rows,log.read_text())
    data=(heading+''.join('\t'.join(map(str,r))+'\n' for r in rows)).encode()
    if traces and not table.exists():
        with table.open('xb') as f:f.write(data)
    assert table.read_bytes()==data
    print('Closed jobs',len(jobs),'stages',len(rows),'GMP',sum(row[2] for row in rows))
    print('Cutoffs',len(totals),'nodes',sum(row[3] for row in totals),
          'intermediate intervals',sum(row[4] for row in totals))
    print('Stage table SHA256',sha256(data).hexdigest())

if __name__=='__main__':main([Path(p) for p in sys.argv[1:]])
