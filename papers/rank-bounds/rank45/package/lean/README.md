# Lean Checking

The public proof entry point is `theory/Rank45Main.lean` inside `project.zip`. Both manuscript editions and the shared proof overview use this same formalization. The project contains all 2,702 retained Lean source files, unchanged in this revision.

The direct endpoint used in the revised exposition is `Rank45Theory.conclusion_of_elementary_coverage`: coverage of hypothetical data implies the rank bound. The stronger three-input endpoint `general_rank_statement_of_rank_arithmetic` remains available. Both were already present in the checked source tree; this revision adds no untested Lean code.

The precise theorem boundary and manuscript correspondence are explained in [scope.md](scope.md).

## Check the supplied source package

From the package root, run:

```bash
python3 -B lean/check.py --sources-only
```

This checks the supplied source identities, resolves the public import closure, binds it and the audit sources to the retained successful record, and reproduces the elementary-case source with the unchanged generator. It uses temporary extraction and does not run Lean. A successful source check must not be described as a successful kernel build.

`project.zip` contains the 2,728 formal-project files other than the computation archive. The unique copy of that archive is `census/source.zip`. The checking script restores it to the project's expected `source/Computation_Source.zip` location when preparing a working project. The original proof and checking scripts can therefore run without path edits.

## Run the Lean checks

Requirements are Python 3.10 or later and the pinned Lean/Lake toolchain `leanprover/lean4:v4.19.0`. Mathlib is locked by the supplied manifest to commit `c44e0c8ee63ca166450922a373c7409c5d26b00b`.

Prepare the working project from the package root:

```bash
python3 -B lean/check.py --prepare
```

This validates and extracts the project to `lean/work/project`; it does not install software or run Lean. With the pinned toolchain installed, open `lean/work/project/theory` and obtain the pinned mathlib cache:

```bash
lake exe cache get
```

Keep the supplied dependency manifests. Then return to the package root and run:

```bash
python3 -B lean/check.py
```

The wrapper validates the payload and invokes the unchanged `scripts/recheck_direct.py`. That driver uses Lake's dependency and source-hash checks, rebuilding local modules sequentially when needed. It checks these targets:

- `Rank45Main`, the public rank proof and five archive witnesses;
- `Rank45Theory.OriginalPipelineArithmetic`, the retained compatibility interface;
- `Rank45Theory.EqualBlockMoment`, the retained full-moment interface.

It then runs `DirectProofAudit.lean`, `RankArithmeticAudit.lean` and `ArithmeticBoundaryAudit.lean`. Their checks include actual proof dependencies, the three arithmetic inputs and the standard axiom allowlist.

Results go to `lean/work/results/current.json`. A kernel run also produces `recheck_direct.log` and `recheck_direct_report.json` there. Missing tools or dependencies give an incomplete check with setup instructions; the wrapper downloads nothing automatically.

## Verification status of this delivery

Fresh source checks resolved the 1,706-module target closure, matched all 1,706 source hashes and three audit files to the retained successful record, and reproduced the elementary input-check source for all 285 census chunks. No Lean toolchain or compiled mathlib cache was available in the packaging environment, so **no fresh kernel build is claimed**.

The last successful Lean 4.19.0 validation is preserved in `checks/history.zip`, under `history/current_verification/`. It checked the same 1,706-module target union and the three audits. Source identity preserves the relevance of that record; it does not turn this delivery's source checks into a new kernel run.
