# Verification guide

[Overview](README.md) · [All manuscripts](papers/README.md) · [Dimension bounds](papers/dimension-bounds.md) · [Rank bounds](rank/README.md) · [Versions and citations](papers/VERSIONS.md)

Choose the companion belonging to the **paper and edition you are reading**. The repository contains several generations of rank and dimension calculations. Their theorem numbers, inputs and commands have distinct scopes.

## Manuscript-to-companion map

| Manuscript | Companion | What it supplies |
| --- | --- | --- |
| Character rings of non-abelian finite simple groups | [Paper](papers/research-drafts/character-rings/CharacterRings.pdf) · [Case index](papers/research-drafts/character-rings/verification/README.md#guide-to-the-calculations) · [Transcript](papers/research-drafts/character-rings/verification/checks/expected.txt) | 21 programs check character products, divisibility and congruence conditions, matrix identities and polynomial eliminations. |
| Dimension bound below 216,000² | [Guide](papers/research-drafts/dimension-216000/START-HERE.md) · [Verification files](papers/research-drafts/dimension-216000/verification) · [Open cases](papers/research-drafts/dimension-216000/OPEN-CASES.md) | Dimension and prime-exponent tables, arithmetic programs, completed checks, and the partial record for the ordinary endpoint. |
| Rank-78 draft | [Guide](papers/rank-bounds/rank78/README.md) · [Proof map](papers/rank-bounds/rank78/Proof-guide.md) · [Census transcript](papers/rank-bounds/rank78/verification/rank/replay.txt) · [Open cases](papers/rank-bounds/rank78/OPEN-CASES.md) | The completed square census through rank 77, nonsquare exclusions through rank 78, and preliminary data for the unfinished even square case at rank 78. |
| Perfect categories through rank 77 | [Guide](papers/rank-bounds/perfect77/README.md) · [Proof guide](papers/rank-bounds/perfect77/Proof-guide.md) · [Class census](papers/rank-bounds/perfect77/companion/census.csv) · [Simple dimensions](papers/rank-bounds/perfect77/companion/types.csv) | The verifier regenerates six text outputs and both CSV files and checks the two manuscript tables. GAP checks the ordinary group tables separately. |
| Infinite families of dimensions | [Manuscript](papers/research-drafts/dimension-families/Families.pdf) · [Guide and tables](papers/research-drafts/dimension-families/README.md) · [Family lookup](papers/research-drafts/dimension-216000/START-HERE.md) | The deductions use the dimension proof and its family indices. |
| 29-page dimension theorem | [Manuscript](papers/Below_5400_squared.pdf) | A computer-free proof. No computational certificate is needed for this paper. |
| 47-page three-prime theorem | [Bounded arithmetic checks](papers/three-prime-dimensions/verification/README.md) | Supporting exact checks outside the computer-free proof. |
| Focused rank-45 revision, 38 / 59 pages | [Package guide](papers/rank-bounds/rank45/package/README.md) · [Checks](papers/rank-bounds/rank45/package/checks/README.md) · [Lean checking](papers/rank-bounds/rank45/package/lean/README.md) | Exact revised manuscripts, census and checking evidence, preserved formal project and successful kernel record, shared overview and diagram. |
| Earlier 24-page general rank theorem | [Edition guide](papers/rank-bounds/general/README.md) · [Verifier](papers/rank-bounds/general/supplement/verify.py) | The finite arithmetic and archived general census accompanying that earlier rank-45 extract. |
| 37-page general and odd rank theorems | [Edition guide](papers/rank-bounds/general-and-odd/README.md) · [Verifier](papers/rank-bounds/general-and-odd/supplement/verify.py) | The extract's general census and odd-dimensional calculations for the bounds 45 and 217. |
| Revised 98-page complete rank manuscript | [Supplement guide](papers/rank-bounds/full/rank-bound-supplement/README.md) · [Proof map](papers/rank-bounds/full/rank-bound-supplement/proof-map.md) | The general covering corpus, terminal exclusions, odd calculations, independent checks, and finite arithmetic used with the perfect-category classification. |
| Original 17-page rank-32 paper | [Original rank companion](papers/rank-bound-supplement/README.md) | The original independent-mode enumeration and certificate through rank 31. |
| 252-page project manuscript | [Release guide](certificates/README.md) · [Manifest](certificates/manifest.json) · [Statement index](certificates/statement-index.tsv) | Original dimension, fixed-dimension, rank and support calculations. The general rank calculation also enables the manuscript's dimension-family filters. |
| 423-page three-prime draft | [Compact companion](papers/research-drafts/p6q6r4/verification/README.md) | The specified bounded checks and preserved source records. It does not establish stronger numerical conclusions that require omitted exhaustive inventories. |

## Running checks

Follow the commands in the selected edition's guide. The original rank-32 companion, the earlier extracts, the focused rank-45 revision and the revised complete rank manuscript have different drivers. In particular, `--full` does not have a universal meaning across these packages.

For the perfect classification, run `python3 papers/rank-bounds/perfect77/companion/verify.py` from the repository root with Python 3.10 or later. It checks the finite parts described in the [guide](papers/rank-bounds/perfect77/README.md). The earlier rank theorem is a separate input.

For the character ring paper, follow the [installation and replay instructions](papers/research-drafts/character-rings/verification/README.md#running-the-calculations). The [driver](papers/research-drafts/character-rings/verification/checks/verify.py) requires Python with assertions enabled. Several of the sporadic group calculations also use Singular or msolve. Section 32 explains the scope of the checks.

To check the integrity of the December drafts, run the following commands from the repository root.

```sh
(cd papers/research-drafts/character-rings && sha256sum --quiet -c SHA256SUMS)
(cd papers/research-drafts/dimension-families && sha256sum --quiet -c SHA256SUMS)
(cd papers/rank-bounds/perfect77 && sha256sum --quiet -c SHA256SUMS)
(cd papers/research-drafts/dimension-216000 && sha256sum --quiet -c SHA256SUMS)
(cd papers/rank-bounds/rank78 && sha256sum --quiet -c SHA256SUMS.txt)
```

The guides for those packages describe the optional arithmetic replays. For the **29 November focused revision**, run the package integrity check from the repository root:

```sh
python3 -B papers/rank-bounds/rank45/package/checks/verify.py
```

The [package guide](papers/rank-bounds/rank45/package/README.md#checking-files) gives the separate commands for arithmetic witnesses, task/row/import accounting, source checks and Lean kernel checking. The exact ZIP and its extracted files are preserved together; publication adds a diagram preview outside the checked package.

The revised complete rank manuscript documents both a bounded audit and full production replays. A terminal replay checks the supplied lists; regenerating an exhaustive census is a different operation. The guides state which operation a command performs and what assumptions its conclusion uses.

The [original arithmetic programs](code/README.md) and [rank-15 input](data/README.md) retain their historical scope. Earlier exploratory programs under `rank/continuation/` are described in their own [guide](rank/continuation/README.md); they are not the companion for the new rank-45 theorem.

## Files and proof status

Checksums identify the exact files in an edition. The mathematical soundness of its reductions, the completeness of enumeration, and the validity of terminal exclusions are separate parts of the argument. The supplied documentation distinguishes these parts.

The rank manuscripts and their companions are supplied as separate editions. Lean formalization of the earlier 24-page paper was still in progress when it was shared. The **29 November focused revision** includes unchanged formal sources bound to a retained successful kernel validation: its direct endpoint is **H ⇒ rank ≥ 45**, where H is coverage of hypothetical data. H is supplied by the conventional source argument and recorded computation, not proved in Lean. The [formal scope](papers/rank-bounds/rank45/package/lean/scope.md) and [revision record](papers/rank-bounds/rank45/package/checks/results/current.json) distinguish this retained validation from the fresh arithmetic/source checks; publication does not claim a new kernel build or full census execution.

For stable code citations and the numbered references into Hexagon, see [Versions and citations](papers/VERSIONS.md).
