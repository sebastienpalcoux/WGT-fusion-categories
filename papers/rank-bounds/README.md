# Improved rank bounds

[Overview](../../README.md) · [All manuscripts](../README.md) · [Dimension bounds](../dimension-bounds.md) · [Rank guide](../../rank/README.md) · [Verification](../../VERIFICATION.md) · [Versions and citations](../VERSIONS.md)

These manuscripts by **Sebastian Burciu, Jingcheng Dong and Sébastien Palcoux** improve the original [17-page rank-32 paper](../Rank32.pdf). The latest draft strengthens the general bound to **78**. The 98-page complete paper supplies the strongest odd-dimensional bounds and the classification of perfect categories. The focused proof has a [29 November revision with a complete package and proof picture](rank45/README.md); every edition retains its matching companion.

## Choose a manuscript

| Edition | Pages | What it contains | Files |
| --- | ---: | --- | --- |
| **Rank-78 draft** — *A rank bound for simple integral modular categories* | 563 | General bound **78**, nonsquare bound **79**, and odd square bound **177** by its own arguments. | [PDF](rank78/Rank-78.pdf) · [TeX](rank78/Rank-78.tex) · [Guide](rank78/README.md) · [Open cases](rank78/OPEN-CASES.md) |
| **Focused revision** — *A rank bound for simple integral modular data* | 38 / 59 | Compact and expanded expositions of the same rank-45 theorem, with overview, diagram, revision letter and complete evidence. | [Compact PDF](rank45/package/compact.pdf) · [Expanded PDF](rank45/package/expanded.pdf) · [Dedicated page, TeX and ZIP](rank45/README.md) |
| **Earlier general bound** — *A rank bound for simple integral modular data* | 24 | The earlier focused proof of rank at least **45**, retained unchanged. | [PDF](general/Rank_bound.pdf) · [TeX](general/Rank_bound.tex) · [Guide](general/README.md) · [Update](rank45/README.md) |
| **General and odd bounds** — *Rank bounds for simple integral modular data* | 37 | A focused proof of rank at least **45**, and at least **217** in odd dimension. | [PDF](general-and-odd/Rank_bounds.pdf) · [TeX](general-and-odd/Rank_bounds.tex) · [Guide](general-and-odd/README.md) |
| **Revised complete manuscript** — *The rank of simple integral modular data* | 98 | Bounds **45 / 217 / 219**, the last in odd nonsquare dimension; broader theoretical restrictions; perfect-category classification through rank 44. | [PDF](full/Rank-modular-data.pdf) · [TeX](full/Rank-modular-data.tex) · [Guide](full/README.md) |

The category bounds concern **non-pointed simple integral modular fusion categories over ℂ**. The rank-45 editions also give algebraic theorems applying to non-pointed based-simple commutative integral fusion rings with a symmetric algebraic Drinfeld map and rotation-admissible cyclotomic modular data, under the precise definitions in each manuscript.

The focused revision is dated **29 November 2026** and is published with its exact supplied files. Its compact and expanded manuscripts have the same scope; the expanded exposition is distinct from the broader multi-result work. The 98-page file is the revised complete edition shared on **20 November 2026**. The 24- and 37-page files are the extracts shared on **19 November 2026**. Their manuscript bytes and companion code remain unchanged.

## Improvement over the earlier work

| Hypothesis | Earlier result | Strongest bound |
| --- | --- | --- |
| General | **32**, in the [17-page paper](../Rank32.pdf) and the [252-page project manuscript](../Manuscript.pdf) | **78**, in the rank-78 draft |
| Nonsquare dimension | **45** from the earlier general bound | **79**, in the rank-78 draft |
| Odd dimension | **57**, in the 252-page project manuscript | **217**, in the 37-page and complete papers |
| Odd nonsquare dimension | **75**, in the 252-page project manuscript | **219**, in the complete paper |

For rank bounds, as for dimension bounds, the investigation deliberately tried to push the AI model to its limits by repeatedly seeking stronger theoretical restrictions. The remaining possibility at **rank 78** has even square dimension. Attainment of **217** in odd dimension remains open. [Rank-78 open cases](rank78/OPEN-CASES.md)

The original [17-page manuscript](../Rank32.pdf), [source](../Rank32.tex), and [verification package](../rank-bound-supplement/README.md) remain a separate reading route.

## The additional classification

The complete paper classifies the **nontrivial perfect weakly integral modular categories through rank 44**, up to braided equivalence. It gives 108 classes in ranks 22, 32, 37 and 44. At rank 44, the 18 deleted-module $A_5$-gaugings are weakly group-theoretical and not group-theoretical. Thus the paper identifies 44 as the least rank for a perfect weakly integral modular category that is not group-theoretical.

The classification concerns perfect categories. The simple-category rank bounds apply to non-pointed **simple integral** modular categories. See Section 10 of the [complete manuscript](full/Rank-modular-data.pdf) for the precise statements and proofs.

## Verification

| Edition | Its own companion |
| --- | --- |
| Rank-78 draft | [Guide](rank78/README.md) · [Proof map](rank78/Proof-guide.md) · [Completed census through rank 77](rank78/verification/rank/replay.txt) · [File inventory](rank78/SHA256SUMS.txt) |
| Focused revision, 38 / 59 pages | [Package instructions](rank45/package/README.md) · [Integrity checks](rank45/package/checks/README.md) · [Lean checking and scope](rank45/package/lean/README.md) |
| Earlier 24 pages | [Instructions](general/README.md#verification) · [Verifier](general/supplement/verify.py) · [Reference census](general/supplement/census/reference-census.zip) |
| 37 pages | [Instructions](general-and-odd/README.md#verification) · [Verifier](general-and-odd/supplement/verify.py) · [Reference census](general-and-odd/supplement/census/reference-census.zip) |
| Revised 98 pages | [Supplement guide](full/rank-bound-supplement/README.md) · [Proof map](full/rank-bound-supplement/proof-map.md) · [Verifier](full/rank-bound-supplement/verify.py) |

The same filenames can contain different implementations in different editions. Run the companion supplied with the selected paper. The focused revision keeps its complete immutable delivery in [rank45/package/](rank45/package/README.md). The complete paper's PDF links to its adjacent `rank-bound-supplement/`; the earlier extracts retain their respective `supplement/` directories.

The complete manuscript distinguishes a bounded audit, checks of stored execution records, full odd replays, and fresh general-census generation. These are separate operations, described in its [guide](full/rank-bound-supplement/README.md). Lean formalization of the earlier 24-page paper was still in progress when it was shared. The 29 November revision preserves a successful kernel validation of the endpoint **H ⇒ rank ≥ 45**, with coverage H supplied externally; its [scope guide](rank45/package/lean/scope.md) states the precise boundary. Source checks, a fresh kernel build and a census replay remain distinct operations.

## References

The three **19/20 November editions** cite **[Hexagon 2611.00233v3](https://hexagonmath.org/2611.00233v3)** for specified earlier results. That identifier refers to the 252-page project manuscript. The **29 November focused revision** is independent of the unfinished research draft and retains its own exact release identity. See [Versions and citations](../VERSIONS.md) for the preserved paths and fixed computational snapshots.
