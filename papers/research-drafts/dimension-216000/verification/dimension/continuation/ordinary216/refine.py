#!/usr/bin/env python3
"""Inspect reflected parts, then check the remaining equations.

A partial run never certifies a branch. No resource limit counts as an
exclusion. The active and empty branches use verify.py unchanged.
"""
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
import argparse, fcntl, hashlib, io, json, os, re, runpy, subprocess as sp, tempfile
import verify
import parallel

root=Path(__file__).resolve().parent
N=root/'N'
sources=[N/'orbit.cpp',N/'screen.cpp',N/'columns.cpp',N/'moments.py',Path(__file__).resolve()]
def sha(path):
    with path.open('rb') as fh:
        H=hashlib.sha256()
        for chunk in iter(lambda:fh.read(2**20),b''):H.update(chunk)
    return H.hexdigest()
def read_count(path):
    with path.open('rb') as stream:
        return sum(1 for line in stream)
def build(tmp,sanitize):
    for x in ('orbit','columns','screen'):
        verify.build(N/(x+'.cpp'),tmp/x,sanitize)

def filter_one(tmp,data,dst):
    """Return exact counts. A case passing by any resource cutoff continues."""
    tally={'input':read_count(data)}
    cur=data
    steps=[('columns',['columns']),('F',['orbit','F']),
           ('degree',['screen','10000','2000']),('A',['orbit','A'])]
    for name,(exe,*args) in steps:
        output=tmp/(name+'.dat')
        with cur.open('rb') as src,output.open('wb') as out:
            p=sp.run([tmp/exe,*args],stdin=src,stdout=out,stderr=sp.PIPE,check=True)
        log=p.stderr.decode()
        final=log.strip().splitlines()[-1]
        match=re.fullmatch(r'(records|tested) (\d+) .*?retained (\d+)(?: .*)?',final)
        assert match and int(match[2])==tally[list(tally)[-1]], final
        tally[name]=read_count(output)
        assert int(match[3])==tally[name], final
        print(name, final,flush=True)
        cur=output
    # A temporary file may be on a different filesystem.
    with dst.with_suffix('.pending').open('wb') as out:
        out.write(cur.read_bytes())
    dst.with_suffix('.pending').replace(dst)
    return tally

def check(data,exe,tmp,trace=None):
    g=runpy.run_path(str(N/'moments.py'))
    count=Counter()
    records=list(g['candidate_graphs'](data,count))
    assert sum(count.values())==read_count(data)
    print('Initial tests', sum(count.values()),dict(sorted(count.items())),flush=True)
    for cap,limit in ((40,100),(400,5000)):
        print('Row and recursion limits',cap,limit,flush=True)
        for side in 'FA':
            survivors=g['search'](records,side,exe,tmp,cap,limit)
            records=sorted(survivors.items())
    indices=[]
    unresolved=[]
    lines=data.read_bytes().splitlines(True)
    for j,r in records:
        if not g['cubic_pair'](r):continue
        indices.append(j)
        print('Joint test',j,lines[j].decode().strip(),flush=True)
        try:
            if g['joint'](r):unresolved.append(j)
        except OverflowError:
            print('Joint search limit',j,flush=True)
            unresolved.append(j)
    print('Joint tests',len(indices),'unresolved',len(unresolved),flush=True)
    if trace:
        for ext,ids in [('joint',indices),('unresolved',unresolved)]:
            trace.with_suffix('.'+ext).write_bytes(b''.join(lines[j] for j in ids))
    if unresolved:
        raise RuntimeError(f'Unresolved indices {unresolved}')
    print('No matrix remains in the input.',flush=True)

def inspect(folder,key):
    results=[]
    for i in range(key['parts']):
        item=parallel.valid(folder,i,key)
        if item is None:continue
        path=folder/f'part-{i:05d}.dat'
        producer=path.with_suffix('.producer').read_bytes()
        pc=re.findall(rb' profiles=(\d+)$',producer,re.M)
        gc=re.findall(rb'^pr (\d+) pref .* graphs (\d+) raw \d+$',
                     path.with_suffix('.graphs').read_bytes(),re.M)
        assert len(pc)==2 and gc
        assert sum(map(int,pc))==item['profiles']==int(gc[-1][0])
        assert item['graphs']==int(gc[-1][1])
        results.append((i,path,item))
    return results

def parts(a,tmp):
    folder=a.parts.resolve()
    key=json.loads((folder/'run.json').read_text())
    assert key['branch']=='reflected' and 0<key['parts']<=8192
    gen=parallel.design('N',key['parts'])
    assert key['sha256_source']==hashlib.sha256(gen.encode()).hexdigest()
    assert (folder/'split.cpp').read_text()==gen
    metadata={'source':{p.name:sha(p) for p in sources+[root/'verify.py',root/'parallel.py']},
              'compiler':os.environ.get('CXX','g++'),'sanitize':a.sanitize}
    metadata['version']=sp.check_output([metadata['compiler'],'--version']).decode().splitlines()[0]
    ident=hashlib.sha256(json.dumps(metadata,sort_keys=True).encode()).hexdigest()[:20]
    work=folder/('tested-'+ident)
    work.mkdir(exist_ok=True)
    print('Filter directory',work,flush=True)
    with (work/'run.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        completed=inspect(folder,key)
        if not completed:raise RuntimeError('No finished parts to check')
        print('Accounted parts',len(completed),'of',key['parts'],flush=True)
        tally=Counter()
        profiles=0
        combined=[]
        for i,path,m in completed:
            record=work/path.with_suffix('.json').name
            dst=work/path.name
            entry={'input':m['sha256'],'settings':metadata}
            prev=json.loads(record.read_text()) if record.exists() else {}
            if (a.again or prev.get('key')!=entry or not dst.exists() or
                    prev.get('sha256')!=sha(dst)):
                print('Filtering',i,flush=True)
                buffer=io.StringIO()
                with redirect_stdout(buffer):
                    counts=filter_one(tmp,path,dst)
                log=buffer.getvalue()
                print(log,end='',flush=True)
                prev={'key':entry,'sha256':sha(dst),'tally':counts,'log':log}
                parallel.write_json(record,prev)
            assert prev['tally']['input']==m['graphs']
            assert prev['tally']['A']==read_count(dst)
            profiles+=m['profiles']
            tally.update(prev['tally'])
            combined.extend(dst.read_bytes().splitlines(True))
        joined=work/'all.dat'
        joined.write_bytes(b''.join(sorted(combined)))
        print('Profiles',profiles,'stages',dict(tally),'retained SHA256',sha(joined),flush=True)
        if not a.filter_only:
            check(joined,tmp/'orbit',tmp,joined)
        if len(completed)<key['parts'] or a.filter_only:
            print('Partial calculation. No conclusion for the branch.',flush=True)
            return
        assert len(completed)==key['parts']
        print('All reflected parts checked.',flush=True)
        parallel.write_json(work/'complete.json',{'key':key,'filter':metadata,'profiles':profiles,
          'tally':dict(tally),'part_hashes':[m['sha256'] for i,p,m in completed],
          'retained_sha256':sha(joined)})
def main():
    if not __debug__:raise SystemExit("Enable assertions and remove PYTHONOPTIMIZE.")
    parser=argparse.ArgumentParser(description=__doc__)
    cli=parser.add_mutually_exclusive_group(required=True)
    cli.add_argument('--parts',type=Path,help="Directory with run.json from parallel.py")
    cli.add_argument('--file',type=Path,help="Raw reflected graph file for a local test")
    cli.add_argument('--final',type=Path,help="Run all later tests on an already filtered file")
    parser.add_argument('--filter-only',action='store_true')
    parser.add_argument('--again',action='store_true',help='Recompute finished filters')
    parser.add_argument('--sanitize',action='store_true')
    a=parser.parse_args()
    if a.filter_only and not a.parts:parser.error('--filter-only requires --parts')
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d)
        build(tmp,a.sanitize)
        if a.parts:parts(a,tmp)
        else:
            if a.file:
                residue=tmp/'pass.dat'
                filter_one(tmp,a.file,residue)
            else:residue=a.final
            check(residue,tmp/'orbit',tmp)
            print('Only the supplied input was checked.')
if __name__=='__main__':main()
