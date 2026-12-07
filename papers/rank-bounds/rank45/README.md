# Focused rank-45 revision

[Repository overview](../../../README.md) · [Compare rank editions](../README.md) · [Versions and citations](../../VERSIONS.md#focused-rank-45-release) · [Verification](../../../VERIFICATION.md)

**A rank bound for simple integral modular data**  
Sebastian Burciu, Jingcheng Dong and Sébastien Palcoux

This is the **29 November 2026 revision** of the [earlier 24-page focused paper](../general/Rank_bound.pdf), published in this repository on **7 December 2026**. It proves rank at least **45** for non-pointed simple integral modular fusion categories, through the more general algebraic statement of Theorem A.

**[Download the complete package](rank45.zip?raw=1)** · **[Read the compact manuscript](package/compact.pdf)** · **[Read the revision letter](package/revision.pdf)**

## Read the revision

| Document | Pages | Files |
| --- | ---: | --- |
| Compact manuscript | 38 | [PDF](package/compact.pdf) · [TeX](package/compact.tex) |
| Expanded exposition of the same theorem | 59 | [PDF](package/expanded.pdf) · [TeX](package/expanded.tex) |
| Shared proof overview | 2 | [PDF](package/overview.pdf) |
| Proof in one picture | 1 | [PDF](package/diagram.pdf) |
| Revision letter responding to the 28 November reports | 2 | [PDF](package/revision.pdf) · [TeX](package/revision.tex) |

The compact and expanded manuscripts have the **same focused scope**. They retain the odd-dimensional exclusion through rank 44 as a step of the general proof. For the stronger odd-dimensional bound 217, use the [37-page paper](../general-and-odd/README.md); for the broader rank theory and perfect-category applications, use the [98-page manuscript](../full/README.md). The earlier 24-page edition and its own companion remain available unchanged.

## Proof in one picture

Click the picture to open the original vector PDF.

[![Proof of the rank-45 bound: integer coordinates, character restrictions, census coverage and five archive obstructions](diagram.png)](package/diagram.pdf)

## Code, evidence and Lean checking

The complete archive contains all **42 files** of release **`rank45-2026-11-29`**. Its exact extracted contents are also available in [package/](package/README.md):

| Folder | Contents |
| --- | --- |
| [Lean checking](package/lean/README.md) | Complete formal project, checking entry point and precise formal scope |
| [Census](package/census/README.md) | Frozen computation sources and data, numerical checks and current metadata correction |
| [Checks and evidence](package/checks/README.md) | Integrity verifier, coverage accounting, independent checks, referee attachments and preserved validation records |

From the repository root, verify the exact package with:

```sh
python3 -B papers/rank-bounds/rank45/package/checks/verify.py
```

For the remaining commands, follow the [package instructions](package/README.md#checking-files). The [recorded revision checks](package/checks/results/current.json) distinguish fresh arithmetic, source, import and generator checks from the retained successful Lean kernel validation and full census records. The Lean endpoint is **H ⇒ rank ≥ 45**, where H is the external coverage input described in the [coverage argument](package/checks/coverage.md). Publishing this package does not add a new kernel build or census replay.

## Exact edition and publication note

**Permanent links:** [This exact package and its manuscripts](https://github.com/sebastienpalcoux/WGT-fusion-categories/tree/7eebe1158950bdd7f6842fa60a1c89495e7ac299/papers/rank-bounds/rank45) · [ZIP at the same commit](https://github.com/sebastienpalcoux/WGT-fusion-categories/raw/7eebe1158950bdd7f6842fa60a1c89495e7ac299/papers/rank-bounds/rank45/rank45.zip).

The ZIP and all 42 extracted files are byte-identical to the delivered 29 November revision. The PNG above is a rendering of its original diagram PDF, kept outside the checked package.

- ZIP SHA-256: `a5965c8f64524a0d95a1007953c0c274267a7d86f7ac4a2c7dc4e462f9f12746`.
- Source/evidence release manifest: [package/checks/release.json](package/checks/release.json), SHA-256 `93dbc4ab141dcd8bb9053fae0977671e297f0600908e2a89be66154d66472edb`.
- Complete extracted-file manifest: [package/checks/sha256.txt](package/checks/sha256.txt).

The revision letter and package README retain their 29 November statement that a public deposit was still pending. This GitHub publication supplies that repository location; the [version guide](../../VERSIONS.md#focused-rank-45-release) records the exact edition for citation. No DOI is assigned here.
