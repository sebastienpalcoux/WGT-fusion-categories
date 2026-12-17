# Negative ternary compression at degree 24

Run `sh run.sh` from this directory with Python 3.10+ and g++ supporting
C++17 and signed 128-bit intermediates. No Python packages or source
tables are needed. The driver compiles into a temporary directory.
The aggregate verification script compares stdout with `expected.txt`.
C++ assertions and Python assertions must be enabled.

The three stages match the proof of Theorem d24:final.

1. `profiles.py` lists the two degree and vacuum-entry multisets,
   then all splittings into ternary inertia orbits of size one or two.
2. `rows.cpp` builds the signed compression matrices on their union
   with the vacuum. Each output line gives a profile identifier, first
   index of the seventh intersection, matrix size, triples giving the
   signed degree, signed vacuum entry and inertia multiplicity, a matrix
   in row-major order, and all possible exterior rows. Each such row is
   preceded by its inertia multiplicity. Integral Schur complements test
   positive semidefiniteness. Their intermediate bounds and exact
   divisions are checked inside the program.
3. `complete.py` enumerates exact Gram decompositions and degree assignments.
   Identical exterior rows may have independently assigned degrees. Positions
   of equal degrees and equal vacuum entries in separate orbits remain
   indexed, so the counts include repetitions up to permutations. The last
   three rejected assignments all require 196 to divide 42.

An optional run with undefined-behavior checks uses
`CXXFLAGS='-O2 -fsanitize=undefined -fno-sanitize-recover=all' sh run.sh`.

## Scope of the counts

The reported 4,969 decompositions use only the restriction of an exterior
row to the central orbits and allow any unassigned exterior diagonal.
In a second audit, each exterior orbit separately had to admit a diagonal
entry in the interval from -3 to 9, congruent to its multiplicity times
the vacuum diagonal modulo 3, for which the enlarged compression had
spectrum in the same interval. This extra check left 15,891 row choices,
4,959 Gram decompositions, 384,548 degree assignments and 291,604 allowing
I3. Both runs left the same three assignments after the degree pairing,
and none after the last transport test. The proof and expected.txt use
the 4,969 count and do not depend on the extra check.
