# Verifying the character ring calculations

Companion to Sébastien Palcoux, *Categorifications of the character rings of non-abelian finite simple groups*. The manuscript and these calculations await complete human verification.

[Find a group or section](#guide-to-the-calculations) · [Driver](checks/verify.py) · [Reference output](checks/expected.txt) · [Dependencies](requirements.txt) · [Checksums](SHA256SUMS)

The [driver](checks/verify.py) runs the 21 programs in alphabetical order. Each program checks a finite step in the proof. For a short example, run `python3 checks/verify_m24_mcl.py` from this directory with Python 3.12. It uses the standard library to recover the eight signed triples for the McLaughlin group and check three tensor products for the Mathieu group on 24 letters.

## Running the calculations

The reference run used Linux, Python 3.12.14, SymPy 1.14.0, python-flint 0.9.0, Singular 4.4.1 and msolve 0.7.5. The last two are separate executables. They must be available on the command search path under the case-sensitive names `Singular` and `msolve`. Install them from [Singular](https://www.singular.uni-kl.de/) and [msolve](https://msolve.lip6.fr/) or from a distribution package. Then run these commands from this directory.

```sh
sha256sum -c SHA256SUMS
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python checks/verify.py > run.txt
grep '^PASS ' run.txt
```

Leave Python assertions enabled. Compare the 21 program names with the [reference output](checks/expected.txt). The order of equivalent choices in diagnostic messages can vary. The driver stops at the first failed subprocess. A complete run produces 21 lines starting with `PASS`. Several polynomial calculations can take minutes. To run a single check, substitute its filename for `verify.py`, for example `.venv/bin/python checks/verify_m24_mcl.py`. No network access or GAP installation is needed for the calculations once dependencies are installed.

## Guide to the calculations

The section numbers refer to the manuscript. The [transcript](checks/expected.txt) records the output between the `START` and `PASS` lines for each program.

| Section | File | Calculation |
|---|---|---|
| 9 | [`verify_local_tests.py`](checks/verify_local_tests.py) | Four degree tests and the tensor square, signed sums and character inequalities for Sp₆(2) |
| 10 | [`verify_sporadic.py`](checks/verify_sporadic.py) | M₁₁, M₁₂, M₂₂, J₁ and J₂, including the degree-36 square |
| 11–12 | [`verify_supplements.py`](checks/verify_supplements.py) | M₂₃ and the Tits group, Higman–Sims and J₃ |
| 13, 24 | [`verify_m24_mcl.py`](checks/verify_m24_mcl.py) | Eight signed triples for McL at 7 and M₂₄ products on all 26 classes |
| 14 | [`verify_held.py`](checks/verify_held.py) | Divisor counts and successive coefficients of the character test |
| 15 | [`verify_rudvalis.py`](checks/verify_rudvalis.py) | Signed degrees and certificates for ordinary character inequalities |
| 16 | [`verify_suz_on.py`](checks/verify_suz_on.py) | Common restrictions and character tests for Suz and O'N |
| 17 | [`verify_fi22.py`](checks/verify_fi22.py) | Fi₂₂ at 11, 13 and 7 |
| 18 | [`verify_co3.py`](checks/verify_co3.py) | Co₃ degree lists, block conditions, projection tests and certificates |
| 19 | [`verify_ly.py`](checks/verify_ly.py) | Intersections of the Lyons lists and the last congruences |
| 24 | [`verify_alternating.py`](checks/verify_alternating.py) | Trivalent determinant resultants, cyclic Gram matrix and trace identities |
| 25 | [`verify_weil.py`](checks/verify_weil.py) | Two rotation identities and the first three unitary moments |
| 25 | [`verify_co2.py`](checks/verify_co2.py) | Co₂ character products, multiplicities and moments |
| 26 | [`verify_crossings.py`](checks/verify_crossings.py) | Character and scalar checks for J₄, HN and Th |
| 27 | [`verify_baby.py`](checks/verify_baby.py) | Baby Monster character data and polynomial elimination |
| 28 | [`verify_fi23.py`](checks/verify_fi23.py) | Fi₂₃ rotation, five-point system and signs |
| 29 | [`verify_co1.py`](checks/verify_co1.py) | Co₁ moment constraints, rotations and slide equations |
| 30 | [`verify_monster_one.py`](checks/verify_monster_one.py) | Monster character products, rank-one projection and final slide |
| 30 | [`verify_monster_two.py`](checks/verify_monster_two.py) | Rank exclusions, local lengths and the rank-two projection |
| 31 | [`verify_fi24_one.py`](checks/verify_fi24_one.py) | Fi₂₄′ rank-one and rank-three exclusions, multiplicities and boundary terms |
| 31 | [`verify_fi24_two.py`](checks/verify_fi24_two.py) | Fi₂₄′ character data, valuation cases, rank-two basis and slide |

## Scope and external inputs

The scripts check the specific finite arithmetic identified in the paper. Ordinary character values, centralizer orders and power maps are external mathematical inputs from the ATLAS and the GAP Character Table Library. On a GAP installation with CTblLib, use `CharacterTable("McL")`, for example, and inspect `Irr`, `SizesCentralizers` and `PowerMap` on that table. The sources give the relevant row identifications or the numerical data. The alternating-group calculation also uses the determinant factors cited in Section 24.

The categorical reductions, diagrammatic identities, general character theory and control of specialization are mathematical arguments in the paper. Replaying the scripts verifies their stated finite calculations. Complete human verification of the research is pending.
