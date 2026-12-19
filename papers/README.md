# Manuscripts

[Current bounds](../README.md) · [Verification guide](../VERIFICATION.md) · [Versions and citations](VERSIONS.md) · [Earlier editions](#earlier-bounds-and-editions)

## Project overview

**[Investigating the weakly group-theoretical problem for fusion categories](Overview.pdf)** · 11 pages · 18 December 2026

Sections 2–3 give the dimension families, rank bounds and classification through rank 77. Sections 4–5 discuss characters, twists and decomposition. Section 6 separates the open cases from the completed calculations and links to the code and data.

[LaTeX](Overview.tex) · [Abstract](overview-metadata.md) · [Revision notes](overview-revision-notes.md) · [Hexagon record](https://hexagonmath.org/2611.00233)

## Dimension bounds

**[Dimension bounds for weak group-theoreticity](research-drafts/dimension-216000/Dimension.pdf)** · 887 pages

Theorem A applies to weakly integral braided categories whose largest square-full dimension divisor is below $216{,}000^2$. Corollary B treats arbitrary weakly integral fusion categories below $216{,}000$ and leaves only five possible exceptions below $300{,}000$. Sections 46–48 cover the infinite families and the open ordinary case.

[TeX](research-drafts/dimension-216000/Dimension.tex) · [Dimension guide](dimension-bounds.md) · [Look up a dimension](research-drafts/dimension-216000/START-HERE.md) · [Open cases](research-drafts/dimension-216000/OPEN-CASES.md)

### Families of dimensions

[Infinite families of dimensions for weak group-theoreticity](research-drafts/dimension-families/Families.pdf) · 8 pages · [TeX](research-drafts/dimension-families/Families.tex) · [Guide and tables](research-drafts/dimension-families/README.md)

The paper treats $p^a q^b r^4$ in every ordering, variation of primes and exponents, and consequences for arbitrary fusion categories. The [cube-free theorem](https://hexagonmath.org/2612.01778v1) implies solvability in every square-free dimension.

## Rank bounds

The category bounds concern non-pointed simple integral modular categories. Two papers supply the strongest results under different dimension hypotheses.

| Paper | Results | Sources and calculations |
| --- | --- | --- |
| [A rank bound for simple integral modular categories](rank-bounds/rank78/Rank-78.pdf) · 563 pages | Rank at least 78 in general and 79 in nonsquare dimension. The open rank-78 case has even square dimension. | [TeX](rank-bounds/rank78/Rank-78.tex) · [Proof guide](rank-bounds/rank78/Proof-guide.md) · [Open cases](rank-bounds/rank78/OPEN-CASES.md) |
| [The rank of simple integral modular data](rank-bounds/full/Rank-modular-data.pdf) · 98 pages | Rank at least 217 in odd dimension and 219 in odd nonsquare dimension. Section 10 classifies nontrivial perfect weakly integral modular categories through rank 44. | [TeX](rank-bounds/full/Rank-modular-data.tex) · [Verification](rank-bounds/full/rank-bound-supplement/README.md) · [Extension through rank 77](#perfect-modular-categories) |

The algebraic hypotheses of the second paper also give results on based-simple fusion rings. For the precise distinction and each edition’s verification files, see the [rank comparison](rank-bounds/README.md).

## Perfect modular categories

[Perfect integral modular fusion categories through rank 77](rank-bounds/perfect77/Perfect.pdf) · 76 pages. The classification gives 298 nontrivial braided classes and 12 multisets of simple dimensions. This extends the 108 classes through rank 44 in the earlier rank paper.

[TeX](rank-bounds/perfect77/Perfect.tex) · [Proof guide](rank-bounds/perfect77/Proof-guide.md) · [Class census](rank-bounds/perfect77/companion/census.csv) · [Simple dimensions](rank-bounds/perfect77/companion/types.csv) · [Verification](rank-bounds/perfect77/README.md)

## Character rings

**[Categorifications of the character rings of non-abelian finite simple groups](research-drafts/character-rings/CharacterRings.pdf)** · Sébastien Palcoux · 154 pages

Theorem 1.1 gives uniqueness of complex categorification up to tensor equivalence for the based character rings of $A_n$ with $n\ge 5$, all 26 sporadic groups and several families of Lie type. Proposition 2.1 connects this question to weak group-theoreticity. Complete human verification is pending.

[TeX](research-drafts/character-rings/CharacterRings.tex) · [Groups and proof sections](research-drafts/character-rings/README.md#finding-a-proof) · [Calculations by section](research-drafts/character-rings/verification/README.md#guide-to-the-calculations)

<a id="research-drafts"></a>

## Broader research manuscripts

| Topic | Where to read | Further material |
| --- | --- | --- |
| Prime-exponent families, character fields, twist orders and decomposition | [Prime factors of fusion-category dimensions](Manuscript.pdf) · 252 pages. See Sections 2–3 for characters and twists, Table 6 for families, and Section 31 for decomposition by prime divisors. | [TeX](Manuscript.tex) · [Hexagon v3](https://hexagonmath.org/2611.00233v3) · [Verification](../certificates/README.md) |
| Three-prime dimensions | [Braided fusion categories with dimension dividing p⁶q⁶r⁴](three-prime-dimensions/three_prime_dimensions.pdf) · 47 pages. This paper records the earlier restrictions. [Corollary 2.2 of the families paper](research-drafts/dimension-families/Families.pdf) settles both endpoints, including odd solvability at $5^6 7^6 23^4$. | [TeX](three-prime-dimensions/three_prime_dimensions.tex) · [Proof guide](three-prime-dimensions/README.md) · [Supporting checks](three-prime-dimensions/verification/README.md) |
| Coprime splitting and fusion-ring reconstruction | [Arithmetic restrictions on braided fusion categories of dimension p⁶q⁶r⁴](research-drafts/p6q6r4/p6q6r4_manuscript.pdf) · 423 pages. Theorem B gives a character-table criterion for decomposition. Section 14 treats reconstruction. | [TeX](research-drafts/p6q6r4/p6q6r4_manuscript.tex) · [Compact companion and scope](research-drafts/p6q6r4/README.md) |

The [research guide](research-drafts/README.md) describes how the papers fit together. For the completed calculations and the conditional claims in the long three-prime draft, consult the [verification guide](../VERIFICATION.md).

<a id="short-self-contained-proofs"></a>

## Earlier bounds and editions

The papers and companions below retain their original numbering. Statements about open cases in these editions reflect the results available at the time.

### Short overview

The [eight-page overview of 7 December 2026](https://hexagonmath.org/2611.00233v4) records the bounds available then. Its [PDF](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/207f4420d13afbf747f9012a11850d9722440415/papers/Overview.pdf) and [LaTeX source](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/207f4420d13afbf747f9012a11850d9722440415/papers/Overview.tex) remain available. For the results of 18 December, see the [revised overview](#project-overview).

### Earlier proofs

| Result in that edition | Reason to consult it | Files |
| --- | --- | --- |
| WGT below $5400^2$ with braiding and below $5400$ in general | A 29-page computer-free argument. The current bound also covers both endpoints. | [PDF](Below_5400_squared.pdf) · [TeX](Below_5400_squared.tex) |
| Rank at least 45, focused revision | The 38-page proof and 59-page exposition give the broader modular-data hypotheses, with a proof diagram and Lean verification under an external coverage hypothesis. | [Compact PDF](rank-bounds/rank45/package/compact.pdf) · [Expanded PDF](rank-bounds/rank45/package/expanded.pdf) · [Diagram, Lean files and ZIP](rank-bounds/rank45/README.md) |
| Rank at least 45, original extract | The 24-page version and its own census. | [PDF](rank-bounds/general/Rank_bound.pdf) · [TeX](rank-bounds/general/Rank_bound.tex) · [Companion](rank-bounds/general/README.md) |
| Ranks at least 45 in general and 217 in odd dimension | A 37-page route to the odd-dimensional bound. | [PDF](rank-bounds/general-and-odd/Rank_bounds.pdf) · [TeX](rank-bounds/general-and-odd/Rank_bounds.tex) · [Companion](rank-bounds/general-and-odd/README.md) |
| Rank at least 32 | The original 17-page proof and its independent calculation. | [PDF](Rank32.pdf) · [TeX](Rank32.tex) · [Companion](rank-bound-supplement/README.md) |

## Versions and references

The [version guide](VERSIONS.md) records the Hexagon editions and fixed GitHub snapshots. The [rank calculation guide](../rank/README.md) gives the commands for the original census. The [verification map](../VERIFICATION.md) connects each paper to its code, data and certificates.
