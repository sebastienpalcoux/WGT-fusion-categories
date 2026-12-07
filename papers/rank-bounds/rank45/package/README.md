# Rank 45

**A rank bound for simple integral modular data**  
Sebastian Burciu, Jingcheng Dong and Sébastien Palcoux

Release **rank45-2026-11-29**. This complete package responds to both referee reports dated 28 November. The single fresh revision letter records changes to the reviewed 27 November package.

## Reading files

| Files | Contents |
| --- | --- |
| `compact.pdf`, `compact.tex` | Compact manuscript, 38 pages. |
| `expanded.pdf`, `expanded.tex` | Expanded manuscript, 59 pages (previously 58). |
| `overview.pdf` | One shared proof overview, 2 pages, with references to both editions. |
| `diagram.pdf` | One shared proof in one picture, 1 landscape page. |
| `revision.pdf`, `revision.tex` | One current revision letter, 2 pages. |

Both editions prove the focused general rank-45 theorem. The odd-dimensional exclusion through rank 44 is retained as a step of that proof; the proposed rank-57 extension is not added. The stronger odd-dimensional results and applications to perfect categories belong in the separate broader work. The main theorem, categorical corollary, algebraic datum, font sizes and margins are unchanged. The unfinished research draft remains absent from the references and proof dependencies.

## Checking files

| Folder | Purpose |
| --- | --- |
| `lean/` | Complete formal sources, the Lean-checking entry point and precise proof scope. |
| `census/` | Frozen computation source and data, plus exact numerical checks. |
| `checks/` | Current source review, release identity, checks and results, companion source, and preserved audit evidence. |

Run these commands from this extracted `rank45` directory:

```bash
python3 -B checks/verify.py
python3 -B checks/coverage.py
python3 -B checks/source/starts.py
python3 -B census/check.py
python3 -B lean/check.py --sources-only
```

They check the delivery, recorded arithmetic witnesses, task/row/import accounting, finite starting bounds and source identities. They require Python 3.10 or later. The new referee's independent check requires SymPy and reads the outer ZIP:

```bash
python3 -B checks/referee.py /path/to/rank45.zip --compare-terminal
```

To run the Lean kernel checks, follow [lean/README.md](lean/README.md), then run:

```bash
python3 -B lean/check.py
```

The Lean project and census source are stored once each. The checking entry points restore the original relative paths automatically; no older distribution or manual rearrangement is needed.

## Proof and verification scope

The manuscript now uses the existing direct Lean endpoint: coverage of hypothetical data (`SpecializedCoverage`, denoted H), together with proved archive exclusion, implies the rank bound. [checks/coverage.md](checks/coverage.md) gives the concrete one-way source argument from an actual datum through preprocessing, planning, traversal, emission, collection and full-multiset import. The finite preprocessing outcomes and the recorded successful computation are used in this conventional computer-assisted argument.

H is not proved in Lean. The retained stronger interface from P44, Plo and all-arithmetic-leaf coverage C remains documented in [lean/scope.md](lean/scope.md); this revision does not assert that stronger C. The formal sources are unchanged and match the recorded successful validation. The new checks do not constitute a fresh kernel build or a new full census execution.

The current producer wrapper applies the checked prose correction in [census/scope.py](census/scope.py): newly generated metadata says that odd dimension is excluded through rank 44. The original source archives, historical manifests and receipts remain unchanged. See [census/README.md](census/README.md) for manual extraction and reproduction.

Both manuscripts print the identifier and SHA-256 of [checks/release.json](checks/release.json), which binds the exact current source and evidence. The complete delivered file list is in `checks/sha256.txt`. [checks/results/current.json](checks/results/current.json) records this revision's checks and their limits. Both the 27 and 28 November referee attachments are preserved with their original bytes inside `checks/referee.zip`; historical filenames and instructions retain their original context.

This exact versioned archive is ready for deposit with the article. A permanent public URL or DOI remains to be assigned before publication; the existing GitHub editions are earlier packages.
