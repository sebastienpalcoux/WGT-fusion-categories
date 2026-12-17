#!/bin/sh
# Pass the original verification/dimension as the optional first argument.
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
    for p in [here/'third.py', here/'third.cpp', src/'degree144/mixed/saturated.py']:
        copy(p, temp)
    for p in ['check_four.py','matrix.py','exception.py','odd.py']:
        copy(src/'fourth72'/p,temp)
    for p in ['r16.cpp','status.cpp','rank8.py','shapelist.py','spectral.py','partners.py']:
        copy(src/'degree36'/p,temp)
    run(['python3','-u','third.py'],cwd=temp,check=True)
PY
