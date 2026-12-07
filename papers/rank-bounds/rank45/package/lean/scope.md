# What the Lean proof establishes

The manuscript uses the existing direct implication from coverage of hypothetical data to the rank bound. The formal development also retains a stronger arithmetic-coverage route. Archive exclusion and the mathematical preservation models are proved in Lean; the identification with the executed programs and their completed output is conventional computer-assisted verification.

After `lean/check.py --prepare`, the public entry point is `lean/work/project/theory/Rank45Main.lean`. Names below are in `Rank45Theory` unless qualified.

## The direct rank theorem used by the manuscripts

`SpecializedCoverage`, denoted H in the manuscripts, states that every hypothetical datum satisfying the theorem's hypotheses and having rank at most 44 has a represented row in the fixed archive. `Represents` preserves the dimension, square-free factor, positive root, distinct degree classes, positive multiplicities and full nonunit degree multiset.

The existing theorem in `ElementaryArchive.lean` is:

```lean
theorem conclusion_of_elementary_coverage
    (coverage : SpecializedCoverage) : GeneralRankStatement
```

It is imported by `Rank45Main.lean` and included in the retained `DirectProofAudit.lean` dependency audit. It applies the proved archive exclusion to the row supplied by H. No new Lean source, theorem or assumption has been introduced for this revision.

The manuscripts establish the needed one-way path from a hypothetical datum to an emitted and recorded row. The current implementation review is `checks/coverage.md`; `checks/coverage.py` checks the frozen source identities, nonsquare task partition, complete receipt accounting and exact raw-record-to-Lean-data correspondence. These executable checks support the conventional argument; they do not prove its mathematical invariants. H itself is not proved inside Lean.

## The retained stronger arithmetic route

`RankArithmetic.lean` defines:

```lean
def RankArithmetic : Prop :=
  HighFourScreen.Rank44PreflightArithmetic ∧
    HighFourScreen.OriginalLowerRankArithmetic ∧
    ArchiveCoversSearch originalCensusGates
```

`general_rank_statement_of_rank_arithmetic` proves `GeneralRankStatement` from this input. The conclusion is `45 ≤ n + 1` for the nonpointed, based-simple integral fusion table with symmetric Drinfeld pairing and rotation-admissible modular datum specified in `Datum.lean`.

| Input | Meaning |
| --- | --- |
| P44 | `HighFourScreen.Rank44PreflightArithmetic`: the prescribed rank-44 signatures, exceptional root lists and divisor checks. |
| P<44 | `HighFourScreen.OriginalLowerRankArithmetic`: native case-table equalities and agreement at ranks 40–43; extension to smaller ranks is proved. |
| C | `ArchiveCoversSearch originalCensusGates`: every accepted ordered arithmetic leaf through rank 44 has an archived occurrence with the same square-free part, root and complete nonunit degree multiset, including multiplicities. |

These propositions are defined but unproved in Lean. They are theorem parameters, not added axioms. C quantifies over the accepted arithmetic lists, including lists that are not assumed to arise from a modular datum. The stronger route implies H through `coverage_of_checked_search`; the revised direct proof does not assert C or need the converse from an accepted list to a genuine datum.

`OriginalPipelineArithmetic.lean` retains the older four-input interface for compatibility. Its additional planner receipt is not an assumption of the current public theorem.

## Preservation of a hypothetical datum

The fixed policy is `combinedSourceLeafGates NativeSquareLeafAccepted`. The theorem `original_census_leaf_specification` identifies its leaves with ordered divisor lists satisfying the exact mass equation and completed-policy acceptance.

The theorem `original_census_gates_necessary` proves `PruningNecessary originalCensusGates` using P44 and P<44. It does not use C or an assumed successful execution. This is the recovered mathematical preservation step: a hypothetical datum of rank at most 44 cannot be removed by the fixed arithmetic policy.

The square branch contains an explicit source-shaped path through the finite starts, native checks, listing frontier, grouped workers, forced prefixes, width transfers, exact replay and completed rows. The main endpoints include:

- `ModularData.native_square_source_seed_path` and `ModularData.native_square_planning_frontier_contains_actual`;
- `NativeSquarePlanner.groupedJobs_cover`;
- `ModularData.exact_square_complete_of_fixed_wide_payload`;
- `ModularData.exact_square_complete_contains_actual`;
- `ModularData.native_square_leaf_accepted_of_actual`.

The source order is preserved in the listing model: an ordinary listing stop follows the header and high-bound check but precedes the final interval rejection; a width crossing can also create a task. A worker consumes its fixed prefix before a support fork. An early width transfer retains the longer compatible payload and replays it fully. Cache and deduplication results preserve the modeled candidates and completed rows. Separate modules handle the rank-44 and legacy square continuations.

The nonsquare branch has a different formal interface. `ModularData.native_nonsquare_start_admitted`, `NonsquareFixedSupportPolicy`, `NonsquareAdjustedReplay` and `ModularData.nativeNonsquareLeafAccepted_of_actual` establish a normalized audit of all prefixes and the terminal pair of a completed list. They do not constitute a literal emitted-output theorem for the entire native driver. The identification with the frozen nonsquare loops is conventional source review, including all-children-or-parent splitting, support choices, forced prefixes and arbitrary-precision continuation.

The 47-family correspondence map, exact source bindings and recovered review records are retained in `checks/history.zip`. Their original `COVERAGE_MAP.json` and `coverage_recovery_verification/` paths are preserved under the archive's `history/` root. The census checker reconstructs the former supplement to run its original provenance checks; see `census/README.md`.

## Exclusion of the archive

`ElementaryArchive.lean` proves `no_represented_elementary_entry` from each occurrence's original witness. Its corollary `no_represented_elementary_archived_row` excludes the full archive. This part uses none of P44, P<44 or C.

| Direct witness | Assigned occurrences |
| --- | ---: |
| Primary mass | 9,992 |
| Principal-support gcd | 5,922 |
| Effective prime-square gcd | 2,013 |
| Isolated ternary triples | 28 |
| Four-column trace | 244 |
| **Total** | **18,199** |

These are archived occurrences and assigned witnesses, not counts of distinct modular data. The original archive contains 7,314 square and 10,885 nonsquare occurrences in 285 verified chunks. `Rank45.ElementaryCaseChecks` supplies the additional small-block and trace guards; `Rank45.ElementaryTally` certifies the witness counts. `Rank45.DirectTrace` proves the two direct congruence contradictions.

`conclusion_of_elementary_pruning_and_arithmetic_coverage` composes the proof: preservation supplies an accepted leaf, C supplies its archived occurrence, and archive exclusion supplies the contradiction.

## Correspondence and limits

The manually transcribed arithmetic models are related to the frozen C++/Python source by conventional review. Compiler behavior and historical execution are external. The retained source reviews and selected independent finite replays support the computer-assisted computation; they are not a formal proof of C or a newly replayed full census.

The category-to-datum construction is also outside Lean. The manuscripts retain the dualized first S-matrix label and the central object `U_(i,i*)`; these are human proof steps establishing the formal datum's hypotheses.

Some internal proof methods differ. The manuscript's basis congruences correspond to Lean's coefficient congruences and block-projector lifts. Its general field-conductor and height arguments correspond to the local character-field and effective-row endpoints required by the fixed policy. The detailed correspondence is retained as `FORMALIZATION.md` in `checks/history.zip`; it does not claim that every human lemma has a word-for-word formal counterpart.

The current source tree is unchanged. The retained last kernel validation covers the public and compatibility targets and uses only `propext`, `Quot.sound` and `Classical.choice`. The fresh source/import checks and the unavailable fresh kernel build are distinguished in `lean/README.md` and the current checking report.
