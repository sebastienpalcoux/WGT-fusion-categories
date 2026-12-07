# Delivery Checks

From the package root:

```bash
python3 -B checks/verify.py
```

The verifier requires the reading files and all three checking folders, checks `sha256.txt`, validates the nested archives, and compares the complete preserved formal inventory with its original verification record. Its required-file list is independent of the checksum list, so removing both a required file and its checksum entry is still an error.

## Current files

- `release.json` identifies the 29 November source/evidence release. Its SHA-256 is printed in both manuscripts; it binds the source archives and current review/checking evidence without a circular dependency on the manuscripts themselves.
- `coverage.md` gives the concrete source-to-emission review, including the nonsquare rejection families, the square execution path, exact handoffs and collection. Mathematical necessity is explained in the manuscripts; this file records the implementation correspondence.
- `coverage.py` checks source identities, regenerates the nonsquare partitions, verifies all task receipt and raw-record accounting, and compares the complete degree multisets with the Lean data. Run `python3 -B checks/coverage.py` from the package root.
- `referee.py` is an unchanged copy of the new referee checker. Run `python3 -B checks/referee.py /path/to/rank45.zip --compare-terminal`. It checks all raw degree multisets, the mass, Gram and high-four calculations, and the independent terminal oracle. It requires SymPy. `results/referee.json` records its run and the exact frozen input identity.
- `independent.py` and `results/independent.json` retain the earlier raw-degree audit. Its first-witness allocation agrees with the new check; neither checker uses the assigned witness labels or reruns the producer.
- `source/starts.py` independently compares all finite nonsquare starting/support choices and checks the seed integer bounds. Run `python3 -B checks/source/starts.py`; its result is `results/starts.json`.
- `source/terminal.py` reproduces 19,200 fast/reference comparisons, including 3,000 reference fallback calls, and 320 cap-zero comparisons comprising 200 fallback entries and 120 modulo-eight early exits. Run `python3 -B checks/source/terminal.py`; its result is `results/terminal.json`.
- `results/scope.json` verifies the current prose-only producer correction, including exact source identities, normalized AST equality, idempotence and automatic extraction. `census/check.py` invokes this check and installs `census/scope.py` for optional producer runs.
- `referee.zip` contains the original 27 and 28 November attachments as two dated ZIPs, with their exact original bytes. Historical reproduction instructions identify the inputs reviewed then; the current guides identify this delivery.
- `results/coverage.json` records this revision's task and import accounting. The retained `results/independent.json` and new `results/referee.json` distinguish the two independent archive checks and their exact scopes.
- `results/current.json` records the fresh checks, source comparisons, compilation and visual review, with their limits.
- `config.json` binds the four source/evidence containers to their exact bytes.
- `sha256.txt` identifies every delivered file except itself.
- `source/proof.json` is the common proof specification, including the references and source/PDF identities of both manuscripts.
- `source/build_proof.py` generates the two shared vector PDFs. From the package root, run `python3 checks/source/build_proof.py --output-dir .`; it requires ReportLab and Matplotlib. There are no delivered SVG or PNG variants.

## Preserved evidence

`history.zip` preserves all 140 nonformal files of the preceding verified supplement, with their original names under `history/`. It contains the recorded kernel validation, original checksums, correspondence maps and all earlier audit records. The formal-project files are stored separately in `lean/project.zip`, and the computation archive is stored once in `census/source.zip`. Together these three containers reconstruct the previous supplement exactly. The census checker performs this reconstruction before running its original checking scripts.

`recovery.zip` preserves the 99-file historical recovery dossier, including the original omitted documents, source reviews and their provenance verifier. Its report describes the recovery delivery before this reorganization. Old filenames, layout descriptions, progress statements or references in these two historical archives belong to their original contexts; they are not current instructions or additional assumptions of the manuscripts.

The current mathematical explanation is in the manuscripts, the current formal boundary is in `lean/scope.md`, and the single current revision letter is `revision.pdf`. Both manuscripts use the existing direct Lean endpoint from coverage of hypothetical data; the stronger arithmetic-coverage route remains documented. The historical archives provide evidence and reproducibility without adding a separate theoretical appendix or a second revision letter.
