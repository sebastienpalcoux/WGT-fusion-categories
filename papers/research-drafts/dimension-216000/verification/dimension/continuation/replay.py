"""Run the finite calculations added in this revision. Requires Python 3.10+, g++."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copy2
import sys, os, subprocess as sp, argparse, difflib
root = Path(__file__).resolve().parent
base = root.parent
os.environ.update(PYTHONDONTWRITEBYTECODE='1', PYTHONHASHSEED='0', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
py = sys.executable
def run(tmp, cmd, ref=None, union=False):
    p = sp.run(cmd, check=False, stdout=sp.PIPE, stderr=sp.STDOUT if union else None, cwd=tmp)
    if p.returncode:
        sys.stderr.buffer.write(p.stdout)
        p.check_returncode()
    if ref is None: return p.stdout
    got, want = p.stdout.decode(), ref.read_text()
    if got.strip() != want.strip():
        print(''.join(difflib.unified_diff(want.splitlines(True), got.splitlines(True)))[:3000])
        raise SystemExit('Mismatch with ' + str(ref))
    print('Matched', ref.relative_to(root), flush=True)

def test(tmp,section):
    loc = root/section
    if section in ('third','scalar24','last'):
        run(tmp,['sh',loc/'run.sh',base],loc/'expected.txt',section!='scalar24')
        return
    if section=='common':
        for name in ('r16.cpp','rank8.py','shapelist.py'):
            copy2(base/'degree36'/name,tmp/name)
        run(tmp,['g++','-std=c++17','-O3','r16.cpp','-o','r16'])
        (tmp/'rout1').write_bytes(run(tmp,['./r16','1']))
        for name in ('odd24','mixed24','positive24','family','triples'):
            copy2(loc/(name+'.py'),tmp)
            run(tmp,[py,name+'.py'],loc/(name+'.log'))
    elif section=='three':
        run(tmp,[py,loc/'thresholds.py'],loc/'thresholds.log')
        run(tmp,['g++','-std=c++17','-O3',base/'dyadic6.cpp','-o','dyadic6'])
        run(tmp,[py,loc/'family6.py',base/'dyadic6.py',tmp/'dyadic6'],loc/'family6.log')
        for name in ('quintic5','quintic7','seven257','boxes'):
            copy2(loc/(name+'.py'),tmp)
            run(tmp,[py,name+'.py'],loc/(name+'.log'))
        assert (tmp/'boxes.csv').read_bytes()==(loc/'boxes.csv').read_bytes()
    elif section=='families':
        os.environ['PYTHONPATH']=str(base)
        for name in ('family24','adjoin','adjoin5','full','contact8','cube12-pairs','ledger'):
            run(tmp,[py,loc/(name+'.py')]+(['--write'] if name=='ledger' else []),loc/(name+'.log'))
        import gzip
        with gzip.open(tmp/'ledger.tsv.gz') as a,gzip.open(loc/'ledger.tsv.gz') as b:
            for x in a:
                assert x==b.readline()
            assert b.read()==b''
    elif section=='symbolic':
        os.environ['PYTHONPATH']=str(root/'many')
        for name in ('neutral-tail','cube16','prime176new','prime216','thirtyone','full16','final17','reduce216','lower216','endpoint216','fivecycle','both','prime379','cyclic','swap','neutral8','strongcap','raychart','raypairs'):
            run(tmp,[py,loc/(name+'.py')],loc/(name+'.log'))
        run(tmp,['g++','-O3','-std=c++17',loc/'rayfour.cpp','-o','rayfour'])
        run(tmp,['./rayfour'],loc/'rayfour.log')
    elif section=='fourth':
        for name in ('descent','active'):
            mat=run(tmp,[py,loc/(name+'.py')])
            (tmp/(name+'.mat')).write_bytes(mat)
            run(tmp,['g++','-O3','-std=c++20',loc/(name+'.cpp'),'-o',name])
            p=sp.run(['./'+name],check=True,input=mat,stdout=sp.PIPE,cwd=tmp)
            ref=loc/(name+'.log')
            assert p.stdout==ref.read_bytes()
            print('Matched',ref.relative_to(root),flush=True)
        for name in ('five','seven'):
            run(tmp,[py,loc/(name+'.py'),'descent.mat','active.mat'],loc/(name+'.log'))
        run(tmp,[py,loc/'matrix181.py'],loc/'matrix181.log')
        run(tmp,[py,loc/'singleton.py','descent.mat'],loc/'singleton.log')
    elif section=='extended':
        os.environ['PYTHONPATH']=os.pathsep.join(str(root/u) for u in ('symbolic','three'))
        for name in ('swap37','swap41'):
            run(tmp,[py,root/'symbolic'/(name+'.py')],root/'symbolic'/(name+'.log'))
        for name in ('raynine','ternaryray'):
            run(tmp,[py,loc/(name+'.py')],loc/(name+'.log'))
        run(tmp,[py,root/'families'/'extensions.py'],root/'families'/'extensions.log')
        for prev,cpp in [('seven','sevenray'), ('degree18','fifth')]:
            script=base/prev
            run(tmp,['g++','-std=c++20','-O3',script/'gram8.cpp','-o','gram8'])
            run(tmp,['g++','-std=c++20','-O3',loc/(cpp+'.cpp'),'-o',cpp])
            marks=run(tmp,[py,script/'positive8.py'])
            gram=sp.run(['./gram8'],cwd=tmp,input=marks,stdout=sp.PIPE,check=True).stdout
            for name,cmd in ([('p8five',[py,loc/'p8five.py'])] if cpp=='fifth' else [])+[(cpp,['./'+cpp])]:
                got=sp.run(cmd,cwd=tmp,input=gram,stdout=sp.PIPE,check=True).stdout
                if got.strip()!=(loc/(name+'.log')).read_bytes().strip():
                    raise RuntimeError('Different result for '+name)
                print('Matched', (loc/(name+'.log')).relative_to(root), flush=True)
    elif section=='indices':
        import gzip
        loc=root/'families'
        os.environ['PYTHONPATH']=os.pathsep.join(str(root/u) for u in ('symbolic','three','many'))
        copy2(loc/'ledger.tsv.gz',tmp)
        copy2(loc/'manyrules.py',tmp)
        copy2(loc/'extensions.py',tmp)
        copy2(loc/'swaprules.py',tmp)
        run(tmp,[py,'swaprules.py',root/'symbolic'/'swap.log'])
        names=['rays','fresh']
        if (loc/'exceptions.py').is_file():names.append('exceptions')
        for name in names:
            copy2(loc/(name+'.py'),tmp)
            run(tmp,[py,name+'.py','--write'],loc/(name+'.log'))
            with gzip.open(tmp/(name+'.tsv.gz')) as a,gzip.open(loc/(name+'.tsv.gz')) as b:
                for x in a:
                    assert x==b.readline()
                assert b.read()==b''
    elif section=='five':
        for name in ('q7','audit_counts'):
            run(tmp,[py,loc/(name+'.py')],loc/(name+'.log'))
    elif section=='sixteen':
        run(tmp,[py,loc/'p11-exceptions.py'],loc/'p11-exceptions.log')
        for name in ('ct16','sole144','many144','single72','compressed72','single36','nonunit36',
                     'low','twenty','odd-nine','ratio-masks','sixteen-cap',
                     'minus-lists','ratio36-check','rho-three'):
            if name=='rho-three':copy2(loc/(name+'.cpp'),tmp)
            ext='.log' if (loc/(name+'.log')).exists() else '.out'
            copy2(loc/(name+'.py'),tmp)
            run(tmp,[py,name+'.py'],loc/(name+ext))
    elif section=='fifteen':
        for name in ('thirtysix','wide'):
            run(tmp,[py,loc/(name+'.py')],loc/(name+'.log'))
    elif section=='twelve':
        for name in ('twelve-graph.py','twelve-hom.py'):
            copy2(base/name,tmp/name)
        for name in ('twelve-uniform-graph','twelve-uniform-audit','twelve-active-degree'):
            copy2(loc/(name+'.py'),tmp)
            run(tmp,[py,name+'.py'],loc/(name+'.log'))
    elif section=='many':
        for name in ('dyadic_caps','verify_odd','replacements','unbounded','odd-profile','dual57','verify_multi','recheck_multi'):
            run(tmp,[py,loc/(name+'.py')],loc/(name+'.log'))

        assert (loc/'manyrules.py').read_bytes()==(root/'families/manyrules.py').read_bytes()
        run(tmp,[py,loc/'coverage_many.py',root/'families/ledger.tsv.gz'],loc/'coverage_many.log')
        run(tmp,['g++','-O3','-std=c++17',loc/'all_dyadic.cpp','-o','all_dyadic'])
        run(tmp,['./all_dyadic'],loc/'all_dyadic.log')

def main():
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE','0') not in ('','0'):
        raise SystemExit('Enable Python assertions.')
    parts=['common','scalar24','third','three','many','families','twelve','five','fifteen','sixteen','symbolic','fourth','extended','indices']
    if (root/'last/run.sh').exists():parts.append('last')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--part',choices=parts,action='append')
    for name in parser.parse_args().part or parts:
        with TemporaryDirectory() as tmp:
            test(Path(tmp),name)
    print('All requested comparisons passed.')
if __name__=='__main__': main()
