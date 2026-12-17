"""Run in a temporary directory; no third-party Python packages."""
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as name:
    path = Path(name)
    exe = path / 'rows'
    flags = shlex.split(os.environ.get('CXXFLAGS', '-O2 -Wall -Wextra'))
    subprocess.run([os.environ.get('CXX', 'g++'), '-std=c++17', *flags,
                    here / 'rows.cpp', '-o', exe], check=True)
    prof = subprocess.run([sys.executable, here / 'profiles.py'],
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          check=True)
    print(prof.stderr.decode().rstrip(), flush=True)
    mats = subprocess.run([exe], input=prof.stdout,
                          stdout=subprocess.PIPE, check=True)
    subprocess.run([sys.executable, here / 'complete.py'],
                   input=mats.stdout, check=True)
