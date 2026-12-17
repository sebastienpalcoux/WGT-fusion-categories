"""Full mixed-height calculation. No input files or cache needed."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--ubsan',action='store_true')
    args=p.parse_args()
    flags=['-std=c++17','-O3','-Wall','-Wextra']
    if args.ubsan:
        flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
    names=['matrices','mixed','manydegrees','manymatrix','transfer']
    src=Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        def run(cmd,inp=None,out=None):
            with (d/inp if inp else Path(os.devnull)).open('rb') as f:
                if out:
                    with (d/out).open('wb') as g:
                        subprocess.run(cmd,cwd=d,stdin=f,stdout=g,check=True)
                else:
                    subprocess.run(cmd,cwd=d,stdin=f,check=True)
        for n in names:
            run([os.environ.get('CXX','g++'),*flags,str(src/(n+'.cpp')),'-o',n])
        run([sys.executable,'-B',str(src/'generate.py'),'mixed'])
        run(['./matrices','mixed'],'systems.in','systems.mat')
        run([sys.executable,'-B',str(src/'wild.py'),'mixed'])
        run(['./mixed','both'],'augmented.mat','few')
        run(['./manydegrees','both'],None,'many.in')
        run(['./manymatrix','both'],'many.in','many')
        with (d/'assignments').open('wb') as stream:
            for name in ('few','many'):
                with (d/name).open('rb') as f:
                    shutil.copyfileobj(f,stream)
        run(['./transfer'],'assignments')
        print('Uniform projection variant',flush=True)
        run(['./transfer','--uniform'],'assignments')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    main()

