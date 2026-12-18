# Rank bounds and proof calculations

[Overview](../README.md) · [All manuscripts](../papers/README.md) · [Dimension bounds](../papers/dimension-bounds.md) · [Verification](../VERIFICATION.md) · [Versions and citations](../papers/VERSIONS.md)

## The general rank bound

The rank-78 draft strengthens the general lower bound for **non-pointed simple integral modular fusion categories over ℂ** to **78**, following the earlier bounds 32 and 45. It gives **79** in nonsquare dimension. The complete 98-page paper gives **217** in odd dimension and **219** in odd nonsquare dimension.

| Reading route | Scope | Paper and matching companion |
| --- | --- | --- |
| Rank-78 draft | Rank at least **78** in general and at least **79** in nonsquare dimension | [PDF](../papers/rank-bounds/rank78/Rank-78.pdf) · [TeX](../papers/rank-bounds/rank78/Rank-78.tex) · [Guide](../papers/rank-bounds/rank78/README.md) |
| Focused revision · 38 / 59 pages | Two expositions of rank at least 45, with shared overview, diagram and complete checking package | [Compact PDF](../papers/rank-bounds/rank45/package/compact.pdf) · [Expanded PDF](../papers/rank-bounds/rank45/package/expanded.pdf) · [Dedicated page](../papers/rank-bounds/rank45/README.md) |
| Earlier focused general proof · 24 pages | Rank at least 45 | [PDF](../papers/rank-bounds/general/Rank_bound.pdf) · [Guide](../papers/rank-bounds/general/README.md) · [Update](../papers/rank-bounds/rank45/README.md) |
| General and odd proof · 37 pages | Rank at least 45, and 217 in odd dimension | [PDF](../papers/rank-bounds/general-and-odd/Rank_bounds.pdf) · [Guide](../papers/rank-bounds/general-and-odd/README.md) |
| Revised complete rank manuscript · 98 pages | Bounds 45 / 217 / 219, wider theory, perfect-category classification through rank 44 | [PDF](../papers/rank-bounds/full/Rank-modular-data.pdf) · [Guide](../papers/rank-bounds/full/README.md) |
| Original general proof · 17 pages | Rank at least 32 | [PDF](../papers/Rank32.pdf) · [Original companion](../papers/rank-bound-supplement/README.md) |

The [rank collection](../papers/rank-bounds/README.md) compares the hypotheses of the rank theorems and explains how they apply to the classification of perfect categories.

Rank **78** in even square dimension and attainment of **217** in odd dimension remain undecided. [Rank-78 open cases](../papers/rank-bounds/rank78/OPEN-CASES.md)

## Classification through rank 77

The [classification of perfect integral modular categories](../papers/rank-bounds/perfect77/Perfect.pdf) gives 298 nontrivial classes, including 190 beyond the previous range. It uses the rank-78 theorem for simple categories. See the [proof guide](../papers/rank-bounds/perfect77/Proof-guide.md), [class census](../papers/rank-bounds/perfect77/companion/census.csv) and [verification instructions](../papers/rank-bounds/perfect77/README.md).

## Verification for the new manuscripts

The rank-78 companion contains the completed square-dimension census through rank 77, the nonsquare results through rank 78, and partial records of the rank-78 even square search. [Proof guide](../papers/rank-bounds/rank78/Proof-guide.md) · [Census transcript](../papers/rank-bounds/rank78/verification/rank/replay.txt) · [Source manifest](../papers/rank-bounds/rank78/verification/audit/cert78final.sha256)

The [38-/59-page focused revision](../papers/rank-bounds/rank45/package/README.md) supplies its preserved Lean project, census, source review and checking records; its [formal scope](../papers/rank-bounds/rank45/package/lean/scope.md) identifies the external coverage input. The [complete rank supplement](../papers/rank-bounds/full/rank-bound-supplement/README.md) distinguishes bounded audits, full odd replays, and fresh general enumeration. The earlier [24-page](../papers/rank-bounds/general/README.md#verification) and [37-page](../papers/rank-bounds/general-and-odd/README.md#verification) extracts have their own drivers and source records.

Their companions are separate from the original rank-32 programs described below. The [verification map](../VERIFICATION.md) and [version guide](../papers/VERSIONS.md) identify the corresponding manuscripts and fixed references.

## Original rank-32 calculation

The original general theorem gives rank at least 32. The [252-page project manuscript](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/main/papers/Manuscript.pdf) and the [17-page self-contained paper](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/main/papers/Rank32.pdf) use the same degree equation, local character restrictions and finite verification. The 252-page manuscript also enables its proved dimension-family exclusions within that search. The self-contained paper supplies a complete proof using the same program with those additional filters disabled.

There is one [optimized verifier](../papers/rank-bound-supplement/verify.py), one pair of rank-parameterized generators, and one [certificate](../papers/rank-bound-supplement/certificate-families.json.gz) for the entire range proved in the full article. Ranks 1–9 are excluded analytically. The default computation also checks rank 9 and exhausts every rank through 31. From the repository root, check the published record with

```sh
python3 papers/rank-bound-supplement/verify.py --families --check papers/rank-bound-supplement/certificate-families.json.gz
```

To regenerate every list with four workers and a fresh checkpoint directory, run

```sh
python3 papers/rank-bound-supplement/verify.py --families --jobs 4 --work rank-results
```

The full-article run has 3,012 tasks, 411,325 square-dimension profiles and 122 nonsquare-dimension profiles, with no survivors. The [supplement guide](../papers/rank-bound-supplement/README.md) explains the records, resuming a run, and choosing another rank. For example,

```sh
python3 papers/rank-bound-supplement/verify.py --families --rank 32 --jobs 4 --work rank-32
```

The same recursions accept any positive rank. Bounds whose proof has an upper-rank or support hypothesis are applied only under that hypothesis. Higher-rank computations are exploratory, and the published certificate covers the theorem's range.

## Further rank bounds from the full article

This section records the additional bounds in the **252-page project manuscript**, with its original numbering and computations. Its general and odd bounds precede the improvements above. The following computations have additional hypotheses. Their [manifest entries](../certificates/manifest.json) specify the input files, commands and outcomes. The [statement index](../certificates/statement-index.tsv) identifies their locations in the article.

| Category | Lower bound | Calculation |
|---|---:|---|
| Non-pointed simple integral modular, nonsquare dimension | 33 | Unified calculation R01 through 31; [nonsquare rank-32 check](verify_nonsquare32.py), R03 |
| Non-pointed simple integral modular, odd dimension / odd nonsquare dimension | 57 / 75 | [Paired recursion](code/odd_frontier.py), R06 |
| Square dimension, largest degree smaller than √D/4 / square root not divisible by four / largest degree smaller than √D/5 | 36 / 39 / 46 | [Conditional square searches](square_slices.py), R04 |
| Divisor-minimal slightly degenerate obstruction | 34 (full rank) | [Reduced-table check](verify_scoped.py), R05 |
| Weakly integral braided non-WGT, any / odd dimension | 9 / 41 | [Formal row test](code/formal_check.py), R08, and the odd twist-counting argument |
| Weakly integral non-WGT, any / odd dimension | 7 / 13 | [Small ranks](code/unbraided_small.py), [odd rank eleven](code/odd_unbraided.py), R09–R10 |

Strict weak integrality gives bounds 8 without braiding and 11 with braiding. The fixed-dimension conclusions include rank at least 101 at the modular boundary 29,160,000 and at least 553 at the odd braided boundary 5⁶·7⁶·23⁴.

The shared code under `current/` and `code/` supplies the conditional square, fermion-quotient and odd-dimension calculations. Earlier general searches and the former continuation records are available in the [publication snapshot](https://github.com/sebastienpalcoux/WGT-fusion-categories/tree/independent-referee-2026-11-10). The [release guide](../certificates/README.md) describes the current inputs and checks.
