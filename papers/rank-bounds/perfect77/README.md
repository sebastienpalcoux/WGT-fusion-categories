# Perfect integral modular fusion categories through rank 77

Research draft, 18 December 2026. Prepared with AI. Human verification pending.

[Read the paper](Perfect.pdf) · [Proof guide](Proof-guide.md) · [LaTeX source](Perfect.tex) · [Class census](companion/census.csv) · [Simple dimensions](companion/types.csv)

Theorem 1.1 classifies these categories over the complex numbers up to braided equivalence. The same list covers the weakly integral case. There are 298 nontrivial classes, of which 244 are group-theoretical. All 298 are weakly group-theoretical. Including the rank-one category Vec gives 299.

| Rank | 1 | 22 | 32 | 37 | 44 | 57 | 58 | 68 | 74 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Classes | 1 | 18 | 12 | 36 | 42 | 24 | 30 | 23 | 113 |

No other rank through 77 occurs. The 190 classes beyond rank 44 consist of 130 twisted doubles, 24 semion centralizers and 36 gaugings of the deleted permutation category with a semion.

## Proof dependencies

The [rank manuscript, Theorem A](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/30a7dee50f0fa43f508dbd8d9617a4fa9f3df0b2/papers/rank-bounds/rank78/Rank-78.pdf) supplies the lower bound 78 for non-pointed simple integral modular categories. The [certificate guide](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/30a7dee50f0fa43f508dbd8d9617a4fa9f3df0b2/papers/rank-bounds/rank78/README.md) documents that separate calculation. Its unfinished rank-78 case is outside the classification. This package does not replay the rank-bound certificate.

The earlier [classification through rank 44](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/30a7dee50f0fa43f508dbd8d9617a4fa9f3df0b2/papers/rank-bounds/full/Rank-modular-data.pdf) is Corollary 10.2 of Burciu, Dong and Palcoux. The new proof also uses its sector estimates, cohomology calculations and local modular representation results.

- Sections 2–3 find the intrinsic minimal Tannakian subcategory and reduce to nine possible groups.
- Sections 4–9 complete six group cases, count twisted doubles and settle actions fixing every neutral label.
- Sections 10–15 handle faithful actions with a nontrivial neutral invertible object. Theorem 15.3 gives the two semion signs at rank 74.
- Sections 16–18 exclude a nontrivial perfect neutral category in the remaining cases. Section 19 assembles the classification.
- Appendix A derives the simple dimensions and specifies the group actions used to identify equivalent parameters.

## Reproducing the checks

Run the following commands in the extracted directory. The Python check requires Python 3.10 or later and the standard library. It runs in a temporary directory and leaves the distributed files untouched.

```sh
sha256sum -c SHA256SUMS
python3 companion/verify.py
```

The verifier regenerates both CSV files and the six text outputs, checks the class counts, ranks, sums of squares and uniqueness of the invertible object, and compares the two twelve-row tables in the LaTeX source with the data. Its last line should be `Verified both twelve-row tables in Perfect.tex`.

| File | Reproduced calculation |
| --- | --- |
| [census.py](companion/census.py) · [output](companion/census.txt) | The 486 initial nontrivial parameters give 298 orbits. |
| [dimensions.py](companion/dimensions.py) · [output](companion/dimensions.txt) | The sector degrees give 12 nontrivial multisets. |
| [subgroups.py](companion/subgroups.py) · [output](companion/subgroups.txt) · [notes](companion/SUBGROUPS.md) | Direct permutation checks of subgroup and fixed-point tables for A₆, A₅ and L₂(7). These groups have 501, 59 and 179 subgroups respectively. |
| [affine.py](companion/affine.py) · [output](companion/affine.txt) | Direct enumeration of the three split affine groups in Sections 12–14, including centralizer orders and the class counts 11, 12 and 9. |
| [profiles.py](companion/profiles.py) · [output](companion/profiles.txt) | Exact reciprocal-square lists and signed orbit counts, including 49 profiles before the two sign exclusions in Section 18.5. |
| [projection.py](companion/projection.py) · [output](companion/projection.txt) | Both arithmetic tests in Section 18.5 leave zero survivors among 28,940 tuples. The proof justifies the cutoff for unbounded exponents. |
| [groups.g](companion/groups.g) · [GAP instructions](companion/GROUPS.md) | A separate optional check reads 64 ordinary tables and obtains the nine groups. It also counts the centralizer classes of the alternating group on seven letters. |

These calculations check finite parts of the proof. The mathematical arguments for exhaustion, realizability, cohomology and equivalence are in the paper.

## Reading the census

Each row from P001 to P298 gives one nontrivial braided class. P000 is Vec. Within a construction, fix the cyclic generators and torsor origins as in Appendix A. The `moduli` and `representative` fields give the coordinate orders and the lexicographically least residue vector in an orbit. The `orbit_size` field counts the parameters that represent that class. Changing the chosen generators can relabel classes. The data describe cohomological parameters and omit explicit cocycle and modular matrix entries.

Join the two CSV files on **both** `rank` and `dimension`. Each matched row gives one simple dimension and its multiplicity. For instance, dimension 254016 occurs at ranks 68 and 74, with different multisets. Conversely rank 74 occurs in four different dimensions.

## Building the PDF

The source is self-contained. With a full TeX Live installation, run

```sh
mkdir -p build
for pass in 1 2 3
do
    pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=build Perfect.tex
done
```

The result is `build/Perfect.pdf`. TeX timestamps and file identifiers may differ between builds.
