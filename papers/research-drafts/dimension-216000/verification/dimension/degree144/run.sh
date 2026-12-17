#!/bin/sh
set -eu
# Run in a fresh directory containing the listed source files.
export PYTHONHASHSEED=0
for name in isolate pure seven low joint5 common forms rank8 spectral scalars mixed/high mixed/check mixed/pairs
do
    printf '\n%s\n' "$name"
    python3 "$name.py"
done
printf '\nrank sixteen\n'
python3 r16.py >r16.dat
g++ -std=c++17 -O3 r16.cpp -o r16
./r16 <r16.dat
./r16 315 >rout315
./r16 1575 >rout1575
python3 larger.py
printf '\nactive and neutral contacts\n'
python3 active.py
g++ -std=c++17 -O3 contact.cpp -o contact
./contact <contact.in >contact.out
python3 contact.py
