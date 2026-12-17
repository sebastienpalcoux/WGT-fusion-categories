#!/bin/sh
set -eu
export PYTHONHASHSEED=0
g++ -std=c++17 -O3 r16.cpp -o r16
./r16 1 >rout1
python3 shapelist.py >shapes.dat
g++ -std=c++17 -O3 status.cpp -o status
./status <rout1 >status.out
python3 spectral.py
python3 partners.py
python3 negative.py
