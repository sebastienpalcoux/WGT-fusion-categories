"""Ordinary 216000-square orbit searches. Run with Python 3.10+ and g++ 11+.

Default: regenerate all profiles, stream them to the graph helper, compare
the multiset of graphs with the supplied checkpoint, then complete both
moment searches. --reduced starts at that checkpoint. --sanitize builds
with undefined-behavior diagnostics.
"""
import argparse
from pathlib import Path
import gzip, hashlib, os, runpy, subprocess as sp, sys, tempfile
from collections import Counter

root=Path(__file__).resolve().parent
def build(src,exe,sanitize=False):
    flags=['-O3']
    if sanitize:flags=['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']
    sp.run([os.environ.get('CXX','g++'),'-std=c++20',*flags,src,'-o',exe],check=True)

def generate(cpp,mode,path):
    # Check the entire pipeline, including the producer.
    with path.open('wb') as dst:
        with sp.Popen([cpp,mode],stdout=sp.PIPE) as p:
            try:
                q=sp.run([cpp,'graphs'],stdin=p.stdout,stdout=dst)
            finally:
                p.stdout.close()
            q.check_returncode()
            code=p.wait()
            if code:raise sp.CalledProcessError(code,p.args)

def compare(cache,dst,run):
    with gzip.open(cache,'rb') as f:
        expected=sorted(f)
    if run:
        with dst.open('rb') as f:
            if sorted(f)!=expected:raise RuntimeError('Different graph lists')
    with dst.open('wb') as f:f.writelines(expected)
    return len(expected)


def check(case,cpp,source,tmp):
    g=runpy.run_path(str(root/case/'moments.py'))
    for side in 'FA':
        out=tmp/(side+'.filtered')
        with source.open('rb') as src, out.open('wb') as dst:
            sp.run([cpp,side],stdin=src,stdout=dst,check=True)
        with out.open('rb') as f:print('After',side,sum(1 for _ in f),flush=True)
        source=out
    count=Counter()
    records=list(g['candidate_graphs'](source,count))
    print('Initial tests',sum(count.values()),dict(sorted(count.items())),flush=True)
    for cap,limit in [(40,100),(400,5000)]:
        print('Row and recursion limits',cap,limit,flush=True)
        left=g['search'](records,'F',cpp,tmp,cap,limit)
        left=g['search'](sorted(left.items()),'A',cpp,tmp,cap,limit)
        records=sorted(left.items())
    for j,r in records:
        if 'cubic_pair' in g and not g['cubic_pair'](r):
            print('Cubic overlap',j,flush=True)
            del left[j]
            continue
        print('Joint test',j,flush=True)
        if not g['joint'](r):del left[j]
    if left:
        for j,r in sorted(left.items()):
            print('Unresolved',j,r[:3],flush=True)
        raise RuntimeError('The search did not exclude every matrix.')
    print('No candidate remains.',flush=True)

def part(case,mode,reduced=False,sanitize=False):
    with tempfile.TemporaryDirectory() as temp:
        print('Branch',case,mode,flush=True)
        tmp=Path(temp)
        cpp=tmp/'helper'
        build(root/case/'orbit.cpp',cpp,sanitize)
        data=tmp/'graphs.dat'
        if not reduced:generate(cpp,mode,data)
        num=compare(root/case/(mode+'.gz'),data,not reduced)
        print('Graphs',num,hashlib.sha256(data.read_bytes()).hexdigest(),flush=True)
        check(case,cpp,data,tmp)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--reduced',action='store_true')
    ap.add_argument('--sanitize',action='store_true')
    ap.add_argument('--branch',choices=['active','reflected','empty'])
    a=ap.parse_args()
    for name,case,mode in [('active','P','profiles'),('reflected','N','profiles'),('empty','N','empty')]:
        if a.branch is None or a.branch==name:
            part(case,mode,a.reduced,a.sanitize)
