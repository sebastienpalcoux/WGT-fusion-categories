# Which ranks remain open?

See [Section 212, page 563](Rank-78.pdf#page=563). For a non-pointed simple integral modular category the current lower bound is **78**. In the equality case the global dimension must be an even square. There is no example at that rank in this work.

## Completed results

* [Theorem A, page 1](Rank-78.pdf#page=1) gives the overall bound. The [square calculation through rank 77](verification/rank/replay.txt) has complete ordinary and sanitized transcripts in agreement. The common transcript records 2,265 distinct recursive problems with no remaining intervals.
* For nonsquare dimension, Propositions 10.10, 11.7 and 12.2 exclude rank 78. They cover square-free parts 2, 3 and at least 5. The recorded outputs for [two](verification/frontier/rank/two79.out), [the remaining reservation counts](verification/frontier/rank/u4.out) and [three](verification/frontier/rank/qthree79.out) belong to those arguments. For odd square dimension, Theorem 15.5 gives 177.

## Even square dimension at rank 78

[Sections 195–211](Rank-78.pdf#page=506) contain additional restrictions and the partial enumeration. The [profile table](verification/frontier/audit/final_profiles.tsv) lists 4,196 preliminary profiles. The [direct results](verification/frontier/audit/direct-results.tsv) account for 1,720 of them. The other 2,476 give [2,961 assignments](verification/frontier/audit/final_assignments.tsv) to [2,661 distinct problems](verification/frontier/audit/final_jobs.txt). Some cases overlap. These are counts of search inputs. They do not count surviving categories.

Two revisions matter for interpreting the records.

* Profile 47 once treated two lower bounds on digit sums as equalities. [Proposition 206.8](Rank-78.pdf#page=537) gives five possible pairs. The [separate nine-range check](verification/frontier/audit/complete79.log) left no interval. Its historical job number 25 belongs to the preliminary calculation. The corrected restrictions appear in the archived source.
* Four profiles already follow from a prior theorem. The [independent assignment check](verification/frontier/audit/directcheck79.out) explains why the original tables with 2,665 jobs and 1,716 direct exclusions differ from the final tables. The original job numbers were retained.

The [ordinary](verification/frontier/census.partial.txt) and [sanitized](verification/frontier/ubsan.partial.txt) logs stop before the recursive stage. The [GMP comparison](verification/frontier/audit/wide79.out) concerns a 54-job sample. None is a complete transcript for actual rank 78. There is no saved state of the full recursion to resume. The preliminary support and assignment files are preserved for later review.

**Status on 17 December 2026.** The investigation was stopped. No open calculation is used to infer the universal bound. The manuscripts are research drafts subject to independent mathematical review.
