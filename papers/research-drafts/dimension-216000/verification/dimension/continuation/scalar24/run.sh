#!/bin/sh
# Pass the original verification/dimension directory if not a sibling.
set -eu
here=$(CDPATH= cd "$(dirname "$0")" && pwd)
src=${1:-"$here/.."}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
python3 - "$here" "$src" <<'PY'
from pathlib import Path
from shutil import copy
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory
here, src = (Path(a).resolve() for a in argv[1:])
with TemporaryDirectory() as temp:
    copy(here/'check.py',temp)
    for file in ['r16.cpp','rank8.py','shapelist.py']:
        copy(src/'degree36'/file,temp)
    run(['g++','-std=c++17','-O3','r16.cpp','-o','r16'],cwd=temp,check=True)
    with open(Path(temp)/'rout1','w') as f:
        run(['./r16','1'],cwd=temp,stdout=f,check=True)
    run(['python3','-u','check.py'],cwd=temp,check=True)
PY
