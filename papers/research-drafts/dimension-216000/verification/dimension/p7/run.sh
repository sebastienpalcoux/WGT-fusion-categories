#!/bin/sh
set -eu
cd "$(dirname "$0")"
for solver in mat mask relabel dyadic; do
    "${CXX:-c++}" ${CXXFLAGS:--O3} -std=c++17 "$solver.cpp" -o "$solver"
done
python3 generate.py
python3 matrices.py
python3 inputs.py
python3 mixinputs.py
python3 bone.py
./mat <fixed.in >fixed.raw
./mat <moving.in >moving.mat
./mat <fixedpair.in >fixedpair.mat
./mat <doublepair.in >doublepair.mat
./mask <fixed.raw >fixed.allmask
./mask <moving.mat >moving.allmask
python3 final.py
./relabel <fixed.raw >fixed.mat
for m in 0 1 2; do
    for p in 3 5 7; do
        ./dyadic "$m" "$p"
    done
done
python3 check.py
