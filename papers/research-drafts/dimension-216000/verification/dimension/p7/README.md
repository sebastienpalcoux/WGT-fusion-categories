# Neutral dyadic blocks at 2^7 × 11025^2 in the positive quotient

Run `sh run.sh >replay.log 2>&1` from a writable copy of this directory.
The script uses the Python 3 standard library and C++17. It creates
intermediate files and executables locally. `reference.log` records an
optimized run. A checked build can be run with

```sh
CXXFLAGS='-O2 -fsanitize=undefined -fno-sanitize-recover=all' sh run.sh
```

The same necessary tests apply in the ordinary nonreal case at
2^8 × 11025^2, by the mass and inertia arguments in the text.

## Principal-block calculation

* `degrees.py` is the shared list generator from the valuation-six check.
  `inputs.py` uses its principal lists with all orders of the three proper
  odd entries and both signs of the marked high degree.
* `base.py` and `generate.py` generate the upper square and the lower
  rectangular block of the matrix Q of the proof. The names `fixed` and
  `moving` refer to the two possibilities for the four odd positions.
* `mat.cpp` completes weighted symmetric Q, enforcing its cubic equation,
  with positive semidefinite pruning using H = 8(16I − Q²)W⁻¹.
  Each output record starts with the upper dimension a, the total
  dimension n, and the n diagonal weights, followed by Q in row order.
* `mask.cpp` tests divisibility and the possible supports of the degree
  vector modulo 3, 5 and 7. It reports the input matrices, the matrices
  retained after the rank and parity tests, the surviving matrices and
  their total count of marked degree lists. `final.py` checks both
  surviving matrices and excludes all 80 extensions.

## Mixed-block calculation

* `bone.py` handles the singular case of minimum valuation one by the
  Hadamard equations and the transport tests.
* `matrices.py` generates the two moving cases at minimum valuation zero.
  `mat.cpp` again completes the square. The fixed matrices are reused from
  the principal calculation. `relabel.cpp` identifies equivalent retained
  fixed matrices by signed coordinate changes and overall sign.
* `mixinputs.py` builds the ordered signed degree inputs. The three modes
  of `dyadic.cpp` are `fixed`, `fixedpair` and `doublepair`, numbered 0, 1,
  2 in that order. They are cases 1, 2, 3 in the proof.
* `dyadic.cpp` checks the remaining degrees and possible intersections
  with the principal odd blocks. `dyadic.h` eliminates variables modulo 64
  in the fixed case and `tables.h` tabulates summands with just one upper
  coordinate there. The summary lines for each mode and prime give eight
  counts in order. They count input matrices, retained matrices, groups of
  input residues for both matrix signs, inputs passing the preliminary
  tests, inputs passing the remaining constant equations, visits to the
  residue recursion after its forced rows, degree assignments reaching
  transport, and intersections passing transport.
* A record in `*.covers` gives the size n of an intersection on orbit
  coordinates, its n signed degrees and n orbit sizes, followed by the
  n-by-n principal square in row order. `check.py` verifies the recorded
  matrix and degree totals, absence of intersections outside case 2 at
  five, and the two actions on vectors constant at repeated degrees
  after restoring the unsigned coordinate signs.

This directory checks the new finite calculations. The nonsingular
minimum-one case and the nonsingular fixed case of minimum zero use the
valuation-six tests as indicated in the proof.
