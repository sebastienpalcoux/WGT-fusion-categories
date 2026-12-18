# Overview revision of 18 December 2026

[Read the overview](Overview.pdf) · [LaTeX source](Overview.tex) · [Abstract and authors](overview-metadata.md) · [Previous edition on Hexagon](https://hexagonmath.org/2611.00233v4)

## Changes since 7 December

- The dimension bounds are strict. They cover all weakly integral fusion categories below 216,000 and all weakly integral braided fusion categories with largest square-full divisor below 216,000².
- The [families paper](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/207f4420d13afbf747f9012a11850d9722440415/papers/research-drafts/dimension-families/Families.pdf) covers every divisor of $p^a q^b r^4$ with distinct primes and no bound on $a,b$. It resolves the former odd solvability exception as well as the even case. The overview gives further families and explains how to adjoin and replace primes.
- The [cube-free paper](https://hexagonmath.org/2612.01778v1) of Azzouz, Burciu, Dong and Palcoux is cited in Sections 2.2 and 5.2. The criterion for existence of a prime integral modular category in dimension $L^2$ now applies to every composite square-free $L$.
- For non-pointed simple integral modular categories, the rank bounds are 78 in general and 79 in nonsquare dimension. The stronger odd-dimensional bounds remain 217 and 219.
- The [classification](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/207f4420d13afbf747f9012a11850d9722440415/papers/rank-bounds/perfect77/Perfect.pdf) extends the 108 nontrivial classes through rank 44 to 298 through rank 77. Pages 6–7 give the twelve rows and the rank-74 construction. The discussion of open cases now concerns the dimension and simple-category rank bounds.

The references to the [252-page manuscript](https://hexagonmath.org/2611.00233v3) retain its version-specific numbering. The two companion manuscripts and the accompanying data are available at [the cited WGT revision](https://github.com/sebastienpalcoux/WGT-fusion-categories/tree/207f4420d13afbf747f9012a11850d9722440415). The overview links directly to the [dimension tables](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/207f4420d13afbf747f9012a11850d9722440415/papers/research-drafts/dimension-families/README.md), [class census](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/207f4420d13afbf747f9012a11850d9722440415/papers/rank-bounds/perfect77/companion/census.csv) and [verification instructions](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/207f4420d13afbf747f9012a11850d9722440415/papers/rank-bounds/perfect77/README.md).

## Open cases and verification

Section 6 records the unfinished work at dimension 216,000² and rank 78 separately from the calculations used in the bounds. For the status of individual cases, see the [dimension record](research-drafts/dimension-216000/OPEN-CASES.md) and [rank record](rank-bounds/rank78/OPEN-CASES.md).

The overview and the two companion drafts were prepared with AI. Human verification is pending. To rebuild the 11-page overview with TeX Live, run `pdflatex -no-shell-escape -halt-on-error Overview.tex` three times.
