# Infinite families of dimensions for weak group-theoreticity

Research draft, 18 December 2026. Prepared with AI. Human verification pending.

[Read the paper](Families.pdf) · [LaTeX source](Families.tex) · [Dimension guide](../../dimension-bounds.md) · [All manuscripts](../../README.md)

For distinct primes $p,q,r$ and any nonnegative integers $a,b$, the paper gives the following sufficient conditions for weak group-theoreticity (WGT).

| Category | Its dimension divides | Reference |
| --- | --- | --- |
| Braided fusion category | $p^a q^b r^4$ | Proposition 2.1 |
| Arbitrary fusion category | $p^a q^b r^2$ | Corollary 5.1 |

The primes can occur in any order. In the braided case one may also multiply by any square-free factor coprime to the displayed primes. Corollary 2.2 covers the whole $p^6q^6r^4$ family and gives solvability for its odd-dimensional members. In particular it settles weak group-theoreticity at $5400^2$ and solvability at $5^6 7^6 23^4$.

## Finding other families

- Theorem 1.2 combines the [cube-free theorem](https://hexagonmath.org/2612.01778v1) with restrictions on the prime exponents of a minimal obstruction.
- Sections 2 and 3 cover further exponents and dimensions with four or more repeated primes.
- Section 4 explains when one can vary an exponent, adjoin a prime, or replace one. It uses the [dimension manuscript](../dimension-216000/Dimension.pdf) and its [lookup instructions](../dimension-216000/START-HERE.md).
- Section 5 passes from braided categories to arbitrary fusion categories using Drinfeld centers.

The [divisor table](../dimension-216000/verification/dimension/continuation/families/ledger.tsv.gz), [exponent table](../dimension-216000/verification/dimension/continuation/families/rays.tsv.gz) and [exception lists](../dimension-216000/verification/dimension/continuation/families/exceptions.tsv.gz) belong to the dimension manuscript. A prime on an exception list is undecided by that particular test. The [ordinary case at 216,000²](../dimension-216000/OPEN-CASES.md) remains open.

## Checking the files

From this folder, run `sha256sum -c SHA256SUMS` to verify file integrity. To rebuild the paper with TeX Live, run `pdflatex -no-shell-escape -halt-on-error Families.tex` three times.
