#!/bin/sh
# One thread. Requires a C++17 compiler and Python 3.9+ with assertions.
set -eu
cd "$(dirname "$0")"
for name in matrices degrees mixed manydegrees manymatrix
do
    "${CXX:-g++}" -std=c++17 -O2 -Wall -Wextra "$name.cpp" -o "$name"
done
for basis in principal mixed
do
    echo "Matrix calculation for $basis"
    python3 generate.py "$basis"
    ./matrices "$basis" < systems.in > systems.mat
    python3 wild.py "$basis"
    if [ "$basis" = principal ]
    then
        modes=principal
    else
        modes="oriented both"
    fi
    for mode in $modes
    do
        echo "Degree calculation for $mode"
        ./manydegrees "$mode" >many.in
        ./manymatrix "$mode" <many.in >many.cases
        if [ "$mode" = principal ]
        then
            ./degrees <augmented.mat >lo.cases
            python3 post.py
        else
            ./mixed "$mode" <augmented.mat >lo.cases
            python3 mixedpost.py "$mode"
        fi
    done
done
