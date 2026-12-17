# What remains open at 216,000²?

See [Section 48, page 886](Dimension.pdf#page=886). Theorem A uses the strict bound **Q(n) < 46,656,000,000**, where Q(n) keeps the entire power of every prime occurring at least twice. Corollary B gives the strict bound **n < 216,000** for arbitrary weakly integral fusion categories. The unfinished work does not enter the proofs of these bounds.

## The endpoint

The dimension 216,000² has 431 proper square-full divisors, all covered by the strict bound. Theorem 44.22 excludes the positive quotient at the endpoint. Only the ordinary table remains.

* **Active condition.** Proposition 47.4 uses the full generation of 48,086,848 profiles and 81,852 matrices. The [degree tests](verification/dimension/continuation/ordinary216/evidence/active.log) leave five common pairs, all excluded by the additional divisibility test. The [independent check](verification/dimension/continuation/ordinary216/evidence/check5.log) records the five obstructions. A second arithmetic build stopped during regeneration. The saved comparison list is [P/profiles.gz](verification/dimension/continuation/ordinary216/P/profiles.gz).
* **Reflected case with Y empty.** The degree pairing uses both reflections in Lemma 47.5. An earlier extra sign gave 171 matrices. Discard that count and all earlier reflected runs. The corrected calculation gives [1,076 matrices](verification/dimension/continuation/ordinary216/evidence/empty.log), with none remaining after the two moment tests.
* **Reflected case with Y nonempty.** Five of the 64 parts completed generation. The [part files](verification/dimension/continuation/ordinary216/evidence/parts) include the exact source used for splitting, producer and graph counts, raw matrices and individual hashes. These are parts 0 through 4. They contain 2,525,622 profiles and 134,657 matrices. Parts 5 and 6 were interrupted and their incomplete data are omitted. No complete record exists for any later part.

For the [preliminary test](verification/dimension/continuation/ordinary216/evidence/pilot/diagnostic.log) of the first two parts, the 45,472 matrices gave 15,184 after the first Gram test and 3,972 after the second. An additional degree check retained 37, including any capped cases. The [two matrices reaching the joint test](verification/dimension/continuation/ordinary216/evidence/pilot/passed.dat.left) both failed. This pilot does not cover the other parts. The source under `ordinary216` includes the auxiliary filter and the uncompleted batch driver. They are archived for inspection. There is no complete reflected comparison file for Y nonempty. Absolute compiler paths inside historical metadata identify the originating machine.

## Infinite families

The original [exponent index](verification/dimension/continuation/families/rays.tsv.gz) covers 464,048 of the 464,061 nonunit rows with at least one unrestricted exponent. [Section 46.53](Dimension.pdf#page=881) shows directly that five more rows qualify. Thus at least **464,053** do, without relying on the interrupted attempt to regenerate the entire index. The eight remaining rows are exceptions to this particular generalization. Each original dimension has an exclusion.

A separate [full fifth-exponent calculation](verification/dimension/continuation/extended/fifth.log) covered all 17,673 systems, including 2875, 2971 and 2972. The source uses the repaired cache logic. The unrestricted calculation completed. Its second arithmetic build and the broader [supplementary replay](verification/dimension/continuation/extended/extend-replay.log) stopped before completion. The audit of earlier tables and their transcript are preserved separately.

At 176,400², either 5⁴ or 7⁴ may be replaced by any power of any prime at least 37. This leaves 11, 13, 17, 19, 23, 29 and 31 unclassified by this replacement argument. There is no claim that the families are largest among all possible proofs.

**Status on 17 December 2026.** The investigation was stopped. No example at 216,000² was obtained. The mathematical arguments and their computational hypotheses remain subject to independent review.
