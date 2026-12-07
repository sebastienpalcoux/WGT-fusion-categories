# Census Checking

`source.zip` is the unchanged historical reproduction archive. It contains the frozen census, source programs, exact arithmetic checks and reconstruction commands. The current [scope.py](scope.py) retains its three earlier prose/diagnostic corrections and additionally makes new rank manifests say `Odd dimension excluded through rank 44.` [corrections.json](corrections.json) records the original and current identities, with verified compatibility with the prior correction. Search branches, numerical bounds, raw records and historical receipts are unchanged.

## Check the archived witnesses

From the package root:

```bash
python3 -B census/check.py
```

This reconstructs the preceding verified supplement in a temporary directory and verifies its original checksums before running the unchanged checkers. The default checks all 18,199 assigned witnesses, the supplied finite prefix examples, recovered source-review lineage and current scope correction. It does not rerun the full census or the preprocessing calculations.

The five assigned witness counts are:

| Witness | Occurrences |
| --- | ---: |
| Primary mass | 9,992 |
| Principal-support gcd | 5,922 |
| Effective prime-square gcd | 2,013 |
| Isolated ternary triples | 28 |
| Four-column trace | 244 |
| **Total** | **18,199** |

Each occurrence retains the full degree multiplicities. The 18,199 full multisets in this archive are distinct; they split into 7,314 square and 10,885 nonsquare occurrences. Excluding the archive is separate from showing that every hypothetical datum reaches it.

For the independent checker supplied with the latest referee report, run `python3 -B checks/referee.py /path/to/rank45.zip --compare-terminal`. It recomputes the five obstructions without using the assigned witnesses and requires SymPy. Its first-failure counts differ because all principal primes are tried before the effective-block test; the preserved assigned certificates and Lean proofs are unchanged. It also checks the printed mass, Gram and high-four calculations and the independent terminal oracle. The earlier `checks/independent.py` remains available with its recorded result.

`python3 -B checks/coverage.py` checks the frozen task and collection evidence, including all nonsquare partition keys and the complete raw-record correspondence with the Lean data. Its precise scope and the source review appear in `checks/coverage.md`.

## Optional reproduction

The wrapper exposes the original reproduction commands:

```bash
python3 -B census/check.py --arithmetic
python3 -B census/check.py --partitions
python3 -B census/check.py --full --jobs 8
```

The first also executes the source archive's arithmetic and preprocessing checks. The second additionally regenerates native task partitions. The last recomputes the census through rank 44 and compares its output with the frozen records; it can be expensive. Each installs the current scope correction in its temporary source extraction before running the original verifier. The native options require Linux and a C++17 compiler in addition to Python 3.10 or later. None of these commands downloads software automatically.

For a manual producer extraction that bypasses this wrapper, first run `python3 census/scope.py /path/to/extracted/source`. Only pinned original, prior-corrected or current source states are accepted. Run `python3 census/scope.py --check` to verify the correction independently without executing the census. Historical manifests may retain earlier prose such as a rank-209 cutoff; that text is preserved as evidence, not asserted as a theorem of this release.

Use `--report PATH` to retain the checking result. The supplied results describe exactly which checks were executed for this delivery. Old execution records, independent referee scripts and their logs remain in `checks/history.zip`; recovered original review records are also preserved in `checks/recovery.zip`.

## Source correspondence

The 47-family map and the recovered source-chain checker are retained at their original relative paths inside `checks/history.zip`. Reconstructing that historical layout allows their source hashes and path-sensitive checks to remain unchanged. The square path model, nonsquare completed-list audit and externally executed arithmetic are distinguished in [../lean/scope.md](../lean/scope.md).
