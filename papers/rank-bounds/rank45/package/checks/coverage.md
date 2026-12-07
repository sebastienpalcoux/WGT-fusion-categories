# Coverage: source correspondence and execution evidence

**Release:** rank45-2026-11-29  
**Review date:** 27 November 2026; scope and test-accounting corrections 29 November 2026  
**Scope:** the frozen producer, its finite preprocessing and recorded complete execution, and the import into the unchanged Lean archive.

The source references and execution identities below continue to identify the unchanged historical programs and receipts. The current `census/check.py` entry point installs `census/scope.py` in its temporary extraction. This retains the three earlier prose corrections and changes the generated metadata to `Odd dimension excluded through rank 44.` The exact-byte and normalized-AST checks are in `checks/results/scope.json`; no predicate or numerical search bound is changed. Historical metadata mentioning 209 is not a theorem or cutoff claimed by this focused release.

## The implication being proved

Let H mean: every hypothetical datum satisfying the full manuscript hypotheses and having rank at most 44 has a represented row in the archive. This is the existing `Rank45Theory.SpecializedCoverage`. The unchanged theorem `Rank45Theory.conclusion_of_elementary_coverage` proves H implies the general rank statement by applying the already proved exclusion of every represented archived row.

The argument below follows an actual datum through the necessary source guards, complete planning/traversal, native or unlimited terminal emission, successful collection, and import of the entire degree multiset. It supplies H as a conventional computer-assisted proof using the recorded finite preprocessing and completed execution. It does not prove the stronger assertion C that every arbitrary arithmetic leaf admitted by the abstract policy occurs in the archive. The preserved P44/Plo/C interface remains available, and the finite square preprocessing outcomes still enter the present source argument.

No source digest or receipt is used as a substitute for a necessary mathematical inequality or a source-completeness argument. Conversely, source review alone does not establish that a computation finished. The reviewed programs, the recorded successful preparation/planning/workers, and the fresh checks of the resulting records have separate roles.

## Navigation through the original family map

| Map entries | Concrete correspondence in this review |
| --- | --- |
| N01–N03 | Part A §2: first codegree, complete support choices and top multiplicity. |
| N04–N11 | Part A §§2–6: exact seed mass, packet debt, disjoint reservations, tile ledger, initial caps, heights and the inactive effective flag. |
| N12–N14 | Part B §§5–6: unlimited replay, native terminal guards and full-multiset emission. |
| E07 | Part B §§4–5: width decisions, longer compatible payload and unbounded reconstruction. |
| F02 | The actual-data necessity arguments in Parts A–C, using the finite square preprocessing. The preserved `original_census_leaf_specification` and `original_census_gates_necessary` endpoints are detailed in `lean/scope.md`. |
| F03 | Part B §§7–8: successful planning/worker collection, every emitted row retained, and actual Lean import. |
| S01–S20 | Part C: square structural inputs, execution and cache correspondence; the original map and retained mathematical endpoints remain unchanged. |

## Where the evidence is

| Evidence | Location in this package |
| --- | --- |
| Frozen producer and reference computation | `census/source.zip!supplement/census/reference-census.zip`; source files are under `source/`, preparation at `preparation.json`, and rank records under `ranks/`. |
| Preserved formal project | `lean/project.zip!project/`; theory modules are under `theory/Rank45Theory/`. |
| Original 47-family map and old validation | `checks/history.zip!history/COVERAGE_MAP.json` and the other original records in that archive. |
| Recovered source reviews | `checks/history.zip!history/coverage_recovery_verification/recovered_reviews/`; the complete recovery dossier is also preserved unchanged in `checks/recovery.zip`. |
| Fresh task, raw-row and actual Lean-import accounting | `checks/coverage.py` and `checks/results/coverage.json`. |
| Independent finite starts and seed word bounds | `checks/source/starts.py` and `checks/results/starts.json`. |
| Independent archive exclusion from raw degrees | `checks/independent.py` and `checks/results/independent.json`. |
| Reports motivating this revision | Original attachment `checks/referee.zip`. |

Run the current checking commands from the extracted package root as documented in `README.md`. The release manifest binds the exact source and current evidence; its SHA-256 is printed in both manuscripts.

The fresh accounting check regenerates **8,582 nonsquare task keys**, checks all **12,273 receipts** including **12,104 empty-output tasks**, and matches **18,199 full multisets** to the actual six-part, 285-chunk Lean archive in order. It binds the complete preparation outcome and all 34 source hashes to every rank manifest. The square frontier is justified by the source argument and recorded successful planner execution; it was not freshly regenerated by that checker.

The reported 18,198 native rows, one exact row, 41,915 continuations and 8,576,615,734 visited nodes are historical receipt totals. No new full census or Lean kernel execution is claimed.


## A. Nonsquare starts and prefix rejection predicates

### Claim and scope

Fix a nonpointed based-simple integral datum satisfying the manuscript's rotation and modular hypotheses, of rank `r <= 44`, and write its dimension as `D=q M^2`, with `q>1` square-free. Write its nonunit denominators in increasing order as `b_1,...,b_(r-1)`. This review proves that the frozen nonsquare start and pruning predicates N01--N11 cannot discard its actual path. It compares the concrete C++ and Python expressions with the displayed mathematical inequalities and the retained Lean definitions. It does not infer source correctness merely from a matching digest or a passed execution.

The source is the unique `supplement/census/reference-census.zip` inside the delivered `census/source.zip`. Paths below are relative to the reference archive's `source/` directory. The source is unchanged. The argument requires ordinary exact-integer semantics on the native operations; the separate emission/width review treats the transfers, machine ranges, task collection and archive. There is no fresh Lean kernel execution here. The source statements and proof terms cited below are the preserved development, whose previous kernel record is separately bound to their bytes.

**Conclusion for this scope:** all actual-path rejection obligations N01--N11 have a one-way justification below. No new source rejection was found without a corresponding necessary condition. This is not an equivalence theorem for every arithmetic list admitted by the formal policy, and it does not by itself prove the external census proposition C.

### 1. Prefix state and cache invariant

For a prefix `P` of length `s` and `h=r-1-s` remaining labels, let

`L=lcm(P)`, `E=q L^2-sum_(b in P)(L/b)^2`.

Then `L|M`, `E>0`, and

`E/L^2 = 1/M^2 + sum_(b in the actual tail) 1/b^2`.

The source advances by `g=gcd(L,b)`, `k=b/g`, `e=L/g`, and replaces `(L,E)` by `(Lk, Ek^2-e^2)`. It therefore maintains exactly this invariant. Denominators are appended in increasing order, so the current `run` is the multiplicity of the final denominator in the prefix. All earlier runs are closed.

`Facts` is zero-initialized by `prepare_support` (C++216--237). Each child first copies its immutable parent (`extend_facts`,154--214). Its fields have the following exact meanings:

* `prime_part[t]` is the largest positive t-power dividing a seen denominator, or zero if none is divisible by t; `at_prime_part[t]` counts occurrences at that height.
* `principal_at_height[t]` is the union of support-prime divisibilities among those occurrences; `at_height_positions[t]` is precisely their chronological position set.
* `packets[p]=sum_(p|b) floor(c_b/h_p)` and `doubles[p]=sum_(p|b) floor(c_b/(2h_p))`, where `h_p=(p-1)/2` and `c_b` is the observed multiplicity.
* `eligible[J]` counts seen denominators divisible by at least one p in J, counting each position once.
* For q=3 or5, `odd_capacity[p]` sums `a_b floor(c_b/a_b)` over odd multiples b of p, with `a_b=h_p` when q|b and `a_b=q h_p` otherwise.
* `pure_ramified` is true exactly when q is one of2,3,5,7, the full support has three primes, and a pure q-power denominator has been seen.

These interpretations follow directly by induction. When a new t-height exceeds the old one, the source resets its count and both masks to the new position; equality adds that position; a smaller height leaves the fields unchanged. A packet count increases exactly at a multiple of its packet size in an ordered run. The eligibility mask is increased once for each nonempty J intersecting the current denominator support. Passing a copied child state and retaining the parent slot prevents sibling state from being reused as an ancestor state.

The corresponding exact identities are `NativePacketLedger.push_reflects`, `NativePrimeHeightFacts.pushUsingLoop_reflects`, `NativeHeightMaskFacts.push_reflects`, `NativeOddPacketLedger.push_reflects`, and `NativeThreePrimeLedger.push_reflects`. Their `Reflects` definitions give these equalities, rather than assume that a cached test happens to agree on supplied examples.

### 2. N01--N04: starts, support, multiplicity and seed mass

#### N01: the first codegree

Python `engine_src/nonsquare.py:38--55` enumerates every integer `f` with `8<=f<=r-2`, factors it as `q B^2`, and retains `q>1`, `B>1`, `f!=8`. The manuscript's square-codegree coordinates give the exact first codegree `q B^2<=r-2`; squarefree codegrees and codegree8 are excluded. Below45 the nonsquare pairs `(q,B)` are `(2,3),(2,4),(3,2),(3,3),(5,2),(6,2),(7,2),(10,2)`. Hence the actual pair is enumerated. This agrees with `NativeNonsquareStartAdmitted` and `native_nonsquare_start_admitted`.

#### N02: complete support choices

The dimension must be even below45. Every dimension prime occurs in M, so its full support contains the prime divisors of `2 B q`. Let `F=B(q)` be the ramified-fiber bound and `I=max(4,F)` for q=3, otherwise `I=F`. The joint activity bound gives

`I + F sum_(p odd, p in support, p not dividing q)(p-1) <= r`.

There are at least three support primes, and at codegree18 at least four. Python59--79 enumerates exactly the subsets satisfying these constraints. In C++633--656 the recursion has one omit branch and one include branch for each optional prime; required primes are already in `support`, and their costs are subtracted once before recursion. Therefore the actual support is retained. No distinction is made between observed prefix support and selected full support.

The formal endpoint is `native_nonsquare_supports_of_denominator_head`, using `ActualNonsquareSupports` and `NativeNonsquareSupports`. Supported primes satisfy `p<=r`, as follows also from the displayed cost/fiber bounds; the native prime list through r therefore contains them.

#### N03: exact top multiplicity

For the actual multiplicity m of the largest nonunit degree, positivity and the vacuum term give `1<=m<f`. At every odd defect-one prime p of f the residue block gives `m<=f-1-(p-1)/2`. Codegree18 has m even and at most10. At `f=4q` with q an odd prime the block shapes give `m=j(q-1)/2`, `1<=j<=7`. At an odd denominator in even q the degree class is dyadically paired. These are exactly Python83--104 and the redundant native start caps. The eight resulting ranges are written explicitly in `NonsquareInitialMultiplicity`; the actual head theorem has no census input.

The later selected-m interval restriction is also safe: while the prefix remains B, the next denominator equals B if fewer than m copies have been consumed, and is greater than B once all m copies have been consumed. This is an exact class-count condition, not an additional bound.

#### N04: seed mass loop

For each set J of odd unramified support primes, at least `F sum_(p in J)(p-1)` positions are eligible for J. The m initial B positions can contribute at most m, and only if some p in J divides B. Every other eligible denominator is at least `t_p=(floor(B/p)+1)p`. For a threshold t, the source takes the maximum demand over groups with every `t_p>=t`, subtracting the optimistic initial credit. These are nested lower bounds on the number of tail denominators at least t.

Descending through distinct thresholds and using cumulative maxima gives an upper bound on the reciprocal-square mass: each newly reserved position is put at its smallest permitted threshold; all remaining positions are put at B+1. In units of B^2, the vacuum contributes at most1/36, because the maximal degree is at least6. The source rejects only if its upper bound is below `qB^2`.

Python's Fraction loop and C++451--483 have the same thresholds, group maxima, final ordinary-floor override and mass increments. For C++, `common=lcm(6, thresholds)` makes every division exact after multiplication by `common^2`; `(B*common/t)^2` is precisely the scaled `B^2/t^2` term. `NativeSeedMassLoop.nativeSeedMassLoop_eq_reserved` identifies the loop with this reservation sum; `native_seed_mass_possible_dimension_support` proves the actual start passes it.

An independent finite enumeration in `checks/source/starts.py` compared every start/support set at ranks1--44, giving143 rank/start pairs and469 rank/start/support cases. Maximum support size was4 and activity size3, within the allocated5 and4. Maximum seed common was2730, scaled target238492800 and a crude scaled accumulator upper bound320681725. Thus the native seed computation has ample integer range. This bounded check supplements the finite enumeration argument; it does not run the census.

### 3. N05: packet and small-activity tests

Only odd support primes not dividing q populate `activity_primes` (C++221--225). They consequently have positive even dimension valuation. This is exactly the hypothesis that the revised six-packet statement must retain.

For each such p, the complete and open-run packet credit is

`h_p packets[p] + (run mod h_p if p divides last else 0)`.

The remaining deficit below the required `F(p-1)` is truncated at zero. The packet/Hall reservation argument assigns these deficits to distinct remaining positions; their sum is at most h. C++487--494 computes this exact sum, with an early return on its nondecreasing partial sums. The dyadic plane branch uses the optimistic maximum number of additional single and double packets that h slots and the open remainder could supply. Its sum must be at least6. Source floor divisions match `NativePacketLedger.packetTest` exactly.

When q=3 or5, p>=5, and `eligible[{p}]+h<2F(p-1)`, the actual active class is below the two-fiber threshold. Its p-active denominators are odd; at q-free denominator classes the equal-block argument forces q half-prime packets. The source's closed `odd_capacity`, the last-run remainder modulo `a_b`, and h free future slots therefore dominate the required `F(p-1)`. This is C++495--505 and the exact `NativeOddPacketLedger.packetTest`. The source trigger is an upper bound on all actual active labels, so it may be used to establish the small-activity hypothesis.

For the related mass test, `mass_possible` does not receive the exact run. It grants the open run the larger credit `a_b-1`; that only weakens rejection. Future odd multiples of p are at least the first odd multiple at or above the tightened lower endpoint. `native_low_activity_odd_packet_path_open` and `native_low_activity_odd_mass_path_open` prove these list and cached bounds without a run receipt.

Python `engine/nonsquare_exact.py:15--34` recomputes the ordinary debt and dyadic plane statistics directly from `groupby(prefix)`; it omits the stronger native odd-capacity cut. Its final `joint_packets` checks all subsets' union quotas. Both are therefore necessary on the actual path.

### 4. N06: mass bounds and three-prime reservations

All native mass tests use the lower endpoint after the selected-m and tile interval restrictions. Write this endpoint as u and set `A=L^2 scale`. The exact residual identity and `M>=6u` imply

`E scale <= sum_tail ceil(A/b^2) + ceil(A/(36u^2))`.

Each required tail denominator is at least u. Replacing it by u, or by a justified larger floor, raises this right-hand side. Therefore a strictly smaller computed upper bound cannot occur on the actual path. C++285--289 implements the ordinary case. The scale is positive after the native range guard; the exact ceilings use `1+(A-1)/denominator`, with A positive.

For any support prime t, the complete degree list has at least2 nonunit t-free labels, at least3 for t=2 or5. A t-free degree has denominator divisible by the full t-part of M. The source's observed maximum t-part divides that full part. The count at the current maximum gives optimistic credit: if the height grows, none of those old positions is t-free; if it stays fixed, precisely those positions are t-free. Thus `minimum-at_prime_part[t]`, truncated at zero, is a safe missing count, and rounding u upward to a multiple of `max(t,prime_part[t])` is a safe denominator floor. This is C++322--330 and `prime_free_prefix_rounded_debt_of_dimension_prime`.

For an activity subset J, `eligible[J]` is an optimistic count of earlier active positions, so the remaining quota must fit in h slots. Every future eligible denominator is at least the minimum over p in J of the next multiple of p above u. C++414--430 is exactly this count/mass inequality, proved by `jointPrefixMassGateFor_of_actual_prefix`.

#### Three support primes

With only three support primes, every nonunit degree contains at least two, so the three prime-free families are disjoint. Each such family meets every principal block, giving a witness denominator containing the neighboring block prime. In particular every support-prime square divides M: choose a t-free witness in the principal p-block for t different from p; the degree and denominator both contain p.

C++334--382 reserves each prime-free family at the forced part `max(current part,t^2)`. It distinguishes the current height being final from growing later. At final height, the number of t-free nonunit labels is3 modulo4 for t=2 and2 modulo3 for t=3. At growing height the whole family is still future. Taking the smaller permissible debt is conservative. A missing principal neighbor requires one future witness; several missing neighbors strengthen a single reserved floor by their maximum, not by incorrectly adding distinct positions. The additional mass subtraction is exactly one replacement of the ordinary floor by that stronger floor. Any clipped wide threshold is weaker.

The source adds these reservations only because the three actual omission families are disjoint. If a pure q-power denominator has appeared, its prime-power codegree forces q-free degrees to have pure q-primary twist. They are disjoint from activity outside q; the source may therefore add the missing q-free quota to the outside-activity quota (C++377--382).

At h<=9, C++386--412 tries all eight choices of which of the three prefix heights are final. The actual final/growing choice is among them. Final heights contribute their exact position masks and congruence-adjusted missing counts; growing heights contribute no old positions and the full minimum count. The actual prime-free families give pairwise-disjoint position masks and a sum of missing counts at most h, so this choice passes.

The source cache equality is established by `NativeThreePrimeLedger` and `NativeThreePrimeChoiceLoop`, not merely the endpoint name. In particular `primeFreeUncertainNeed` is the native residue formula, `primeFreeFixedNeed` is its final-height formula, and `choiceLoop` has the same two-level intersection tests and three nested two-option loops. `nonsquare_adjusted_native_scale_replay` collects these gates at the literal tightened lower endpoint.

Python's `remaining_mass_possible` recomputes the ordinary free-family and joint-activity mass bounds, at fixed positive scale2^32, and omits the native additional three-prime refinements. It is a weaker necessary test. Its extra `_effective_three_prime_room` is addressed in Part A, section 6 below.

### 5. N07--N10: tiles, initial caps and heights

#### N07: greedy doubling-chain reservations

These statements concern **denominators**, not degrees. In a defect-one ternary mixed block the denominators are `(z,2z,2z)`. Three mixed blocks at `(z,2z)` can be replaced numerically by one equal triple at z and two equal triples at2z. Thus the mixed count at each closed z can be reduced modulo3 without changing total multiplicities or increasing future obligations. In the quinary case a `(4,4)` count block splits into two `(2,2)` blocks, and five `(2,2)` mixed blocks can be replaced by two equal quintuples at each denominator. The least mixed count is `(3*remaining) mod5` and consumes twice that many positions at z and at2z. Nonnegativity gives the source's `need<=remaining` test. Dyadic odd-denominator classes are even.

Process z in increasing order. First pay the existing obligation at z, then reserve the newly forced positions at2z. The replacement exchanges above give a normalized tiling with precisely the greedy choices. Every positive pending obligation must be attained by the actual future list; its total cannot exceed the number of unconsumed labels. Consequently it is safe to reject a skipped target, to cap the next denominator at the first target, or to force that target if all h slots are already reserved. For an open run, the Python helper prepays the minimum of its seen multiplicity and the obligation at that run before comparing the remaining debt with h.

At q=3,z=2, an equal triple would be an effective norm-four row, which is excluded. Thus all remaining copies at z=2 are mixed, accounting for C++'s exceptional `need=2*remaining`, rather than the residue-only choice. This is the `TernaryNoEqualTwoTiles`/`ExceptionalTernaryTileCounts` branch.

`Tiles.close` is C++75--103; its interval use is584--596. The queue is sorted because new target2z increases with z, and descendants only write from their parent's end index onward. Copies of the head/end/debt indices restore the parent state on return. `NativeDefectTileLedger`, `NativeDefectTileRuns`, `NativeTilePrefixRealization` and `NativeTileQueueBounds` record the exact ledger and interval interpretation. Python `defect.defect_tiles` applies the ordinary rule separately for each of2,3,5 dividing q; each is necessary, so applying all available rules remains safe. It does not impose the stronger exceptional q=3,z=2 choice.

#### N08: initial run cap

If `prefix.front()==prefix.back()`, monotonicity says every seen denominator is B. Its length is at most the full class multiplicity, already bounded by `f-1-(p-1)/2` at an odd defect-one p. Thus C++571--574 cannot reject the actual initial run. The precise source predicate is `nativeInitialRunGuard`, and its necessity theorem derives it from the actual multiplicity profile.

#### N09: the twice-square height guard

At D=2M^2, a denominator-p label for odd prime p lies in an equal dyadic block. Its effective row has norm p^2; the effective height argument gives `p || M`. Hence `p^2` cannot divide any prefix lcm L. C++515--521 checks this for p>=5, while the separate denominator-three line checks `9` not dividing L. The same guard with the two terminal denominators is safe because they also belong to the actual list. The Python helper recomputes the identical condition. `denominator_prime_dyadic_height` and `nativeEffectivePrimeHeights_of_actual` require no rank59 assumption; the source comment's older rank description is not an additional premise.

#### N10: codegree18

The manuscript's small-effective-row result gives at most10 copies at denominator3 in twice-square dimension and `3` not dividing their degree, hence `9` not dividing M. The native six-copy alternative is conditioned on initial denominator2, which is impossible below45 by the codegree8 exclusion. Thus the applicable source cap is10. A prefix count cannot exceed the total. This verifies C++599--600 and Python248--253. The formal statement `nativeEighteenMultiplicityGuard_of_actual_prefix` handles the impossible six-copy alternative explicitly.

### 6. N11: the effective refinement is unreachable on actual data

This is the main simplification of this review. It is not necessary to establish a converse meaning for the more complicated `effective_missing` code to prove preservation of genuine data.

The source enables the refinement only at q=3 with sorted prime support `{2,3,p}`, p>=5 (C++227--228). A denominator-p label has ternary defect one. Its ternary block is either an equal triple or a mixed block with denominators p,2p,2p. An equal triple would give an effective norm-p^2 row. The prime-square support result requires at least four dimension primes, contrary to this three-prime support. Therefore every occurrence at p requires two at2p, and on the complete list

`2 m_p <= m_(2p)`.

For a prefix ending at z with h remaining positions, let c_p,c_(2p) be its observed counts. If z<=2p, at most h further copies of2p can occur. If z>2p, no further copy can occur. In either case

`2 c_p <= c_(2p) + h * 1_(z<=2p)`.

The native code maintains exactly these two counts and updates its flag by OR with the strict reverse inequality (C++185--195). The flag starts false, and the displayed inequality holds at every prefix, including both terminal insertions. It therefore remains false throughout the actual traversal. The additional returns in `effective_count_room`275--282 and the corresponding effective-mass section290--316 are never reached on genuine data. Python `_effective_three_prime_room`172--216 returns true at its initial comparison for the same reason, including the complete-list invocation.

The complete mathematical chain is explicit in `ThreePrimeTernaryPackets.three_prime_ternary_prime_denominator_doubled_count`, `ThreePrimeEffectivePrefix.doubled_count_prefix_bound`, `NativeEffectiveFacts.push_unforced`, and `native_selected_effective_flag_unforced`. These statements use the actual datum, support and dimension hypotheses, with neither C nor a supplied execution invariant. This verifies the precise **frozen** producer branch without substituting the stronger optimized historical partner test.

### Reviewed source identities

- `engine_src/nonsquare.cpp`: `6172185086208f6dee8ca9e1c3a7d91a2dae77947b4f0d78ae9970c8b349616a`
- `engine_src/nonsquare.py`: `91c8ec20285a275ce3e34ebcb5799136cc2113ed4bbae3e079b0e082a1fb5ea3`
- `engine/nonsquare_exact.py`: `8677bdb2e281356f583200cedc90964032610e87eadcccc1432c32d6ec12d3b1`
- `engine/defect.py`: `4d6f8926b00e950a5bc830eb9ba907f79c70d55d0f2a958afd238d0b256d30a3`

## B. Nonsquare traversal, terminal emission and archive transfer

### Scope and conclusion

This review concerns the frozen producer in `census/source.zip!supplement/census/reference-census.zip!source/`. The reference ZIP has SHA-256 `930547c7156974c7b6af6c52025c61bd93de01014f10c766d166a16bd4753ffc`. It reads the actual source, rather than inferring source correctness from a matching digest. The necessity of the pruning predicates N01–N11 is treated in Part A of this review. The argument below establishes the remaining one-way implication: a prefix of a hypothetical datum is traversed or transferred to exact arithmetic, its genuine terminal row is emitted, and a successfully completed recorded run retains that full row in the archive.

This is conventional source review. It does not verify a compiler, operating system or historical hardware execution. The finite checker `checks/coverage.py` separately verifies the recorded task/row/import identities. It does not rerun the producer or establish source correctness by testing.

No counterexample or unaccounted branch was found in the execution code. Subject to the proved necessity of the pruning guards, the traversal below covers the actual-data path. Its conclusion is sufficient for `SpecializedCoverage`; it is not a proof of the stronger `ArchiveCoversSearch` assertion about all admitted arithmetic leaves.

### 1. Prefix invariant

Let a hypothetical datum have rank `r<=44`, dimension `D=q M^2`, and ordered nonunit denominators `b_1<=...<=b_(r-1)`. Put `B=b_1` and let `m` be the multiplicity of `B`. At a prefix `P=(b_1,...,b_s)`, put

```
h = r-1-s,
L = lcm(P),
E = q L^2 - sum_{b in P} (L/b)^2.
```

The coordinate lemmas give positive integers `L,E,M`, `L|M`, and

```
E (M/L)^2 = 1 + sum_{remaining labels} d_i^2.
```

All nonunit degrees are at least six. The genuine next denominator satisfies

```
max(last(P), floor(sqrt(L^2/E))+1) <= b
    <= floor(sqrt((36h+1)L^2/(36E))).
```

For `g=gcd(L,b)` and `k=b/g`, the exact update is

```
L' = k L,   E' = E k^2 - (L/g)^2.
```

The strict lower endpoint ensures `E'>0`. Both native recursion and unlimited continuation implement these formulas. Along the path the full support is `S=supp(M)=supp(D)`, the fixed worker key is an initial segment of the same denominator list, and the facts cache and tiling state describe that prefix. The last two invariants are established in the pruning review. None is an assumption about the eventual output.

### 2. Task and support selection

#### Python partition

Source: `engine_src/nonsquare.py`, `start_pairs`, `supports`, `multiplicities`, `tasks`, `_deep_split_prefixes` (38–157); `engine/starts.py`, `split_prefixes` (25–54).

N01–N03 retain the true start and top multiplicity. The support enumeration inserts the required primes, then uses `combinations(optional,size)` to enumerate every remaining subset. Its size and activity-budget conditions are necessary. The genuine support therefore appears and makes the `any(seed_mass_possible(...))` retaining its actual top multiplicity true.

The initial split state is `(B repeated m times, L=B, E=qB^2-m, h=r-1-m)`. A breadth step either keeps its parent as a worker key or replaces it by **every integer child** in the exact interval. A node is deleted only if that interval is empty. Budget and depth limits keep the whole parent, never a subset of children. Induction on the queue replacements shows that the union of worker cylinders covers the initial cylinder. Replacing a parent by all its children also preserves disjointness. Hence one retained worker key lies on the genuine list. The later prefix-comparability check rejects overlapping keys; overlap rejection is a checked partition property, not a pruning rule.

The old `engine/starts.py` also contains obsolete rank-34 entry points. The current producer calls only its rank-independent `split_prefixes`. Current `engine_src/nonsquare.py` supplies the start, multiplicity and task functions. Likewise it imports helper predicates from `engine/nonsquare_exact.py`, not that file's obsolete complete-search entry point. Thus the old rank restriction does not limit this traversal.

#### Native support loop

Source: `nonsquare.cpp` 633–656 and 707–733.

The initial mask contains the ramified primes, primes of `B`, and two. Recursion visits the exclusion and inclusion branch of each optional prime, subtracting exactly its activity cost on inclusion. The genuine support has sufficient budget by N02 and is therefore reached. The fixed prefix passes the smoothness test because every denominator divides `M`. The necessary seed bound passes and the search starts at `(P=[B],L=B,E=qB^2-1,h=r-2)`.

The Python and native support loops have the same required set, inactive-fiber budget and minimum support. Both explicitly refuse support-counter overflow. The fresh partition check regenerates all 8,582 nonsquare keys through rank 44 and compares them exactly with the stored keys. The largest fixed-prefix integer is 35, within the native unsigned parser range.

### 3. Recursion, fixed prefixes and caches

Source: `nonsquare.cpp` 154–214, 216–248 and 566–629.

Suppose a node satisfies the invariant and lies on the genuine list. Its prefix rejection guards pass by N04–N11. The interval contains the next genuine denominator; the selected-run rule and pending-tiling tightening retain it by their corresponding necessity results.

Until the fixed worker key is consumed, lines 625–627 visit its next entry. Afterwards, `visit_denominators` visits every `S`-smooth integer in the interval. Its cached portion is the complete smooth list through 1,000,000, rebuilt and sorted for each support. Above that cutoff, recursion chooses every nonnegative exponent of each support prime. The test `a>hi/p` stops exactly when the next product exceeds `hi` and prevents overflow. Unique factorization proves completeness; the cached and uncached portions are disjoint.

For an ordinary child the code closes the previous run when necessary, appends the denominator, copies and updates the parent facts, and makes the exact gcd state update. The tiling state is passed by value. Descendants write pending obligations only at or beyond their parent's `end`; returning restores the parent's active pending interval. Each child facts slot is copied afresh from its immutable parent before its update. Earlier siblings therefore cannot alter the state on the genuine path.

Every descent reduces the number of remaining positions. The supports and child intervals are finite. There is no search cap deleting a path. An interrupted or failed implementation run is marked incomplete by the driver.

### 4. Native arithmetic and width transfers

Source: `nonsquare.cpp` 61–69, 113–118, 285–320, 566–621 and 680–682.

`U` is unsigned 64-bit and `W` unsigned 128-bit. Before interval or mass arithmetic, the code transfers the node if `L>2^58` or `(36h+1)L^2>2^128-1`. Otherwise `h<=42`, `E>=1`, `L<=2^58`, and a chosen denominator satisfies `b<7L<2^61`. For `k=b/gcd(b,L)`,

```
E k^2 <= E b^2 <= (h+1/36)L^2 < 2^128.
```

Both products and the nonnegative residual subtraction fit in `W`; the left-associated intermediate also fits since `k>=1`. Before forming `L*k` the code tests `L>UINT64_MAX/k` and transfers the already appended child if necessary. Before any terminal trial, `hi>UINT64_MAX/L` transfers the entire node, so every native terminal `M=kL` fits.

The mass scale is `min(2^32,floor(floor(Wmax/L^2)/(h+1)))`. It is positive and ensures `(h+1)L^2*scale<=Wmax`. Each ceiling mass is at most `L^2*scale`; the ordinary sum has at most `h` terms plus the vacuum term. The target also fits because `E<(h+1)L^2`. Since `lo<=L+1`, ordinary prime-part and odd-multiple thresholds fit in `U`. Enlarged thresholds use `W` and are conservatively clipped if wider than `U`. On the genuine path the effective-forced branch is bypassed, as proved in the pruning review. Other losses reserve at most `h` disjoint positions and cannot exceed the ordinary mass. The separate finite start check bounds the seed common denominator by 2730 and its scaled accumulators by 320681725, so the seed lcm and seed mass arithmetic also fit.

The initial floating square-root estimate is corrected using exact `W` comparisons until it is the floor. The arguments here have roots below `2^64`, so its conversion and correction products fit. Prime masks contain only primes through 44; position masks use at most 43 nonunit positions. Counter wraparound throws an exception and cannot lead to a successful receipt.

These state, interval, width and array bounds apply to **every traversed arithmetic node**, not only to the hypothetical-data path: the initial state is exact, the strict child interval keeps its residual positive, and rank decreases along every child. Terminal denominators satisfy `c=M/d<=UINT64_MAX/6`, so pending targets `2c` also fit. There are at most `r-1` closed runs, hence at most that many pending entries, within the allocated vector of length r. The effective-forced test may run on nongenuine branches, but it modifies no shared facts or pending structure; its integer types are unsigned and its operations cannot introduce signed-overflow undefined behavior. The immutable-parent/cache and by-value pending-state arguments apply equally on those branches. Thus processing a nongenuine sibling cannot corrupt the later genuine path. Any thrown failure or failed native exit prevents a successful completion receipt.

`handoff()` emits the **longer of the current prefix and the full worker key**. They are compatible on the worker path. Thus an early width crossing before the assigned key is consumed retains all of that key. The object also carries the full chosen support. It transfers the entire compatible cylinder, with no truncated residual state.

### 5. Unlimited continuation

Source: `engine_src/nonsquare.py` 218–297, helper predicates in `engine/nonsquare_exact.py`, and `engine/denominators.py`.

`exact_rows` verifies that the transferred prefix extends the full worker key, is positive and sorted, and uses a permitted support. These properties follow from the native invariant. It reconstructs `L,E` from `(1,q)` using **every** prefix entry and unbounded Python integers. The genuine residual remains positive and the top multiplicity agrees, so the reconstruction checks pass.

The continuation applies the necessary packet, tile, height and mass predicates, with the same selected-run interval. Its child iterator is complete smooth enumeration. It has no width limit, node budget, timeout or count cap, and every child decreases `h`. The additional effective three-prime branch is bypassed on actual data by the no-forced-equal-block result established in the pruning review. Thus the genuine path reaches a terminal call.

The exact continuation may emit additional arithmetic candidates. Only the implication preserving actual data is needed; extra rows are retained and independently excluded.

### 6. Terminal reconstruction (N12–N14)

Source: `nonsquare.cpp` 523–564 and 601–613; `engine/denominators.py`, `terminal`; `nonsquare.py` 271–291.

With two positions left, their degrees `d<=e` obey

```
M=kL,  d|L,  e|L,  gcd(k,de)=1,
E k^2=1+d^2+e^2,  b=kL/e.
```

These are the manuscript's deletion/gcd identities. If two divides `k`, both degrees are odd, contradicting the equation modulo four. If five divides `k`, its two nonzero degree squares cannot make `1+d^2+e^2=0 mod5`. Hence `gcd(k,10)=1`. Modulo eight the equation then gives `E mod8` in `{1,2,3,5,6}`, proving the global native residue test.

For the genuine next denominator, `gcd(b,L)=L/e`. The source therefore computes the true `k,e`, with residual `1+d^2`. Its lower/upper residual bounds, perfect-square test, divisor condition and emitter coprimality guard all pass. The root has exactly the selected support.

The emitter consumes the last two denominators through the same tiling/facts transitions. The resulting zero-slot packet, union and effective guards pass by the necessity proofs. It emits `[1,d,e]+[M/b for b in reversed(P)]`, precisely the full sorted degree list, with repetitions. The top-multiplicity, two-prime-divisor and prime-free-label filters are necessary, so they cannot remove it. The exact formal counterparts include `actual_terminal_pair_trial_accepts`, `actual_terminal_pair_emit_guard`, `actual_terminal_degree_output_perm`, `actual_terminal_degree_filters`, the selected-multiplicity result, and their assembly `nativeNonsquareTerminalAudit_of_actual_split`.

#### The exact terminal routine includes every genuine pair

For interval width at most 64, it tries every integer `b` and computes the same `k,e,d^2` by gcd and square root.

For wider intervals `degree_divisors` generates every divisor of `L` having at least two distinct prime factors. If `E` is at least the number of eligible divisors, its residue buckets pair every `d<=e` with `1+d^2+e^2=0 mod E`; perfect-square quotient and interval tests retain the genuine pair.

In the remaining branch take the exact support `G` of `k`. It excludes two and five. Both degrees divide the integer `U` obtained by removing the `G`-prime powers from `L`. Since each has at least two distinct prime factors, `|G|<=|S|-2`; hence the support loop includes `G`. Its product `base` divides `k`, and `smooth_interval(1,max_k//base,G)` includes `k/base`, because `Ek^2<=1+2U^2`. The endpoints for `e` express `d<=e`, `d>=6` and `lo<=kL/e<=hi`, including equality. The perfect-square test recovers `d`. Missing support primes belong to `G` because `supp(kL)=S`. Thus this branch also includes the genuine pair.

All Python predicates before yielding the row are necessary. Full multiplicities are preserved, not replaced by a set of distinct degrees.

### 7. Emission, receipts and the raw archive (F03)

Source: `run.py` 158–226, 264–307, 310–399, 426–481 and 564–640.

The worker reads newline-complete JSON. A list is accepted directly; a handoff is processed by fully exhausting the exact generator before the next native record. Malformed or truncated data raise an error. The native process must exit zero and its final diagnostic must match the observed row/handoff counts. A failure cannot become a completed receipt.

Crucially, `accept` writes **every emitted row**, regardless of its terminal obstruction label. The downstream screening algorithms therefore do not need re-proving to establish raw-archive inclusion. Their labels are metadata at this step. An exception aborts the task rather than silently dropping a row.

The coordinator assigns indices from the fixed task list, verifies each returned index, validates and atomically saves each receipt, and marks completion only when all task indices have a receipt with no error. Validation requires zero native exit, exhausted exact continuations, consistent row counts and fixed task identity, including empty-output tasks. On resume, current sources and regenerated keys must match the saved manifest.

`verify_rows` rereads every ledger and checks its ordered raw-record hash, backend counts, reasons and survivors. `report` concatenates **all** ledger rows into the raw census, adding rank/task metadata without dropping a degree vector. `batch_report` copies that census and all receipts to the reference archive.

The assertion that these source programs completed as recorded remains an external computational fact. Fresh finite checks establish that all 12,273 task indices occur exactly once, including 12,104 empty-output tasks, that the raw hashes/counts agree with their receipts, and that the reviewed source bytes match the manifests. The stored totals are 18,198 native rows, one exact row and 41,915 exhausted handoffs. This review does not claim a new full census.

The accounting check also recomputes the canonical SHA-256 digest of `preparation.json.structural`, requires its status to be `complete`, and binds all 44 rank manifests' `preflight_sha256` fields to that digest. The preparation's complete 34-file source map must equal every rank manifest's source map and the hashes of the frozen reviewed source files. Thus the recorded structural-preflight inputs and completed worker records refer to the same source version; this check does not rerun or prove the structural preflight. Square planning completeness rests separately on the reviewed square planner together with the historical successful completion of planning. Receipts account for the planned keys and cannot by themselves establish that planning was exhaustive; this checker regenerates only the nonsquare keys.

### 8. Import into the Lean archive

`project/scripts/make_census.py` reads raw rows in rank/task/emission order, preserves `q`, obtains `M=B*d_max`, and records each nonunit degree with its multiplicity. Its 40-bit class words use six multiplicity bits; the translation checks the encoding bounds.

Independently of that translator, `checks/coverage.py` decodes every class word in the six `Rank45/CensusData/Part*.lean` files. It checks positive multiplicities, distinct degree classes and the absence of leftover high bits. It verifies that each of the 285 chunk definitions points to its corresponding row list and count, that the six parts are imported by `Census.lean`, that `censusChunks` contains all 285 chunks in order, and that `archivedRows` is the displayed flattening of those chunk entries. It then expands the full degree lists and compares the resulting ordered list of `(q,M,expanded degrees)` with the raw census. All 18,199 rows agree in order. Positive roots, square-free kernels and exact dimension identities are independently checked on the raw vectors. An emitted recorded row consequently has a represented occurrence with the same root, square-free part and every degree multiplicity, as required by all components of `SpecializedCoverage` and `Represents`.

### 9. Short manuscript argument supported by this review

Fix a hypothetical datum and its ordered denominator list. The starting and pruning lemmas retain its support, top multiplicity and next entry at every prefix. The nonsquare partition replaces a prefix by all children in its exact interval or keeps the parent, so one worker key lies on the list. The worker's cached state is the prefix state; it consumes its assigned key first, and smooth enumeration contains every later entry. Each native width limit transfers the longer of the current prefix and full key, with unchanged support; exact replay reconstructs the residual from the whole prefix and continues without a width limit. At the final pair, deletion gives `d,e|L`, `gcd(k,10de)=1` and `Ek^2=1+d^2+e^2`; the native trial and every branch of exact divisor enumeration recover the genuine pair. Emission reconstructs the full degree multiset. Completed task records retain every emitted row, and the checked archive translation preserves that multiset. This proves actual-data coverage using the recorded execution; the converse is unnecessary.

### 10. Evidence and formal boundary

The executable finite check is `checks/coverage.py`; its result is `checks/results/coverage.json`. It has `--root` and optional `--report` arguments, reads the package's frozen source/formal containers, uses temporary extraction, and leaves the package unchanged. The report is required to be outside the package. Its scope explicitly excludes native-producer execution, Lean execution and a proof of global `C`.

The result records all 34 source hashes, including:

- `engine_src/nonsquare.cpp`: `6172185086208f6dee8ca9e1c3a7d91a2dae77947b4f0d78ae9970c8b349616a`;
- `engine_src/nonsquare.py`: `91c8ec20285a275ce3e34ebcb5799136cc2113ed4bbae3e079b0e082a1fb5ea3`;
- `run.py`: `e5c44694a54c8358b6b0041026b31399e607750fa5ababce7ddf385c4a234d13`.

The package's three diagnostic-text corrections do not alter search expressions or the reference archive. This review applies to the frozen bytes above; the existing exact-difference record connects their corrected diagnostic copies.

The ordinary source proof together with the recorded completed execution establishes the actual-data coverage used in the manuscript. `Rank45Theory.conclusion_of_elementary_coverage` formally derives the rank bound from `SpecializedCoverage` and the proved archive exclusion. `SpecializedCoverage` remains external to Lean. The stronger three-input arithmetic interface is retained separately and is not claimed to have been discharged by this review.

## C. Square execution, preprocessing and source correspondence

Review date: 27 November 2026.

### Conclusion and scope

The inspected square producer preserves the branch of an actual datum through planning, grouping, a fixed-prefix worker, and any arbitrary-precision continuation. No additional square branch-loss defect was found in these execution steps. This is a conventional source review of the concrete programs, using the already established necessary mathematical restrictions recorded as S01–S20 in `COVERAGE_MAP.json`. It is not a new proof of those restrictions, a fresh census run, a fresh Lean build, or a compiler-correctness claim.

The appropriate conclusion is one-way: an actual square-dimension counterexample of rank at most 44 reaches its complete emitted degree multiset. Combining that statement with the independently checked driver/ledger/archive collection supplies the square part of `SpecializedCoverage`. It does not require every arbitrary arithmetic leaf accepted by a stronger abstract gate to occur in the archive. The existing direct endpoint is `ElementaryArchive.lean`, `conclusion_of_elementary_coverage`; the necessary interface is `OpenObligations.lean`, `SpecializedCoverage` (lines 25–29).

For the source references below, `source/` means
`census/source.zip!supplement/census/reference-census.zip!source/`; `theory/` means
`lean/project.zip!project/theory/Rank45Theory/`; and `reviews/` means
`checks/history.zip!history/coverage_recovery_verification/recovered_reviews/`.
Line ranges refer to the unchanged files inspected in this review.

### 1. Exact source identity and recovered reviews

The following SHA-256 hashes were recalculated from the current extracted source.

| File under `source/` | SHA-256 |
| --- | --- |
| `engine_src/square44.cpp` | `a873df90a43b0b28531363780ff1cf4424e60e34bf17ed8045cde3199870530e` |
| `engine_src/square.py` | `afc733e86399d4980a8837f285fc43c5561db057d721a10eec1f9e34a471a27d` |
| `engine_src/exact_square44.py` | `a44f0b505e9fa2d736afedf97379dfa076c6fb5a7330d36066705c664ff75f4f` |
| `engine_src/exact_square_legacy.py` | `21ea73541909e87408cddfce0f512951d1dbceb52e6f48c48d17ac266390cecf` |
| `engine_src/terminal_fast.py` | `6eed1861a695018296a646edcdfb7ab03f1a773d688c9ab1b6518fd29d6d8a1b` |
| `engine/denominators.py` | `113efe938b13424a391cd4a43c2574912cd7786945e12547def693560a549571` |
| `engine/prefilter.hpp` | `6a9b99c8c4a5259d4e9605479fdad2371d8aab9485397f40f9de6e9e38c0fd68` |

The native file and fast terminal file match the recovered reviewed versions byte for byte. The exact rank-44 continuation has two documented changes after its original review: importing the separately reviewed fast terminal, and relocating the package root. The review independently reversed those changes **in memory**, obtaining the exact recorded hashes:

1. Replacing `parents[1]` by `parents[2]` gives the integrated hash `2c01eb232e895a774c85bf95e4b13324f6d8715cc2b71e3066230823288add83`.
2. Also replacing the fast-terminal import by the former import from `denominators` gives the reviewed hash `0001145ca29c81f9d21d9e5fd23cdbddc5181ba911feedf67176e447504dd008`.

This agrees with `SOURCE_REVIEW_BINDINGS.json` and `reviews/v2-final-integration.json`. The substantive historical records read were `square44-extension.txt`, `square44-exact-continuation.txt`, and `square44-v2-and-complement.txt`. Their scope matters: the extension and continuation reviews establish admissibility and source correspondence, not completion of the census. The present source adapter regenerates a full partition; the historical complement wrapper is not a substitute for the current completion receipts.

The extension review explicitly handles the rank-44 sparse-height thresholds, the 39 mixed high-four signatures and two excluded all-primary roots, and the square starts 4, 5, 6. These are the mathematical/preprocessing inputs to the present review. Their finite receipts remain part of the package's separate preflight verification.

#### Binding the finite preprocessing facts

The retained finite output is `preparation.json.structural` inside `supplement/census/reference-census.zip`, itself retained in the delivery's `census/source.zip`. It is not merely the test fixture `source/tests/lower-structural-audit.json`, whose own scope says that it does not certify a complete primary preflight. The review read the retained preparation record, checked **all** its source hashes against its embedded source files, and checked that all 44 rank manifests bind its canonical structural JSON hash
`54b8723dcdabf91e0ae83af4cbb0c335e71af0119deae95c835196752ad8957e`.
The complete `preparation.json` byte hash is
`2195a6d8a5d2d11e88f6916285970a1a586c452a58c1eaa69b0e45a299a096cf`.

| Required finite fact | Exact producer and retained outcome | Relation to the formal arithmetic interface |
| --- | --- | --- |
| Rank-44 classification | `preflight.py`, 209–235, exhausts `large_four.preliminary(44)` and its omission profiles. The retained output has 39 mixed signatures, 2 mixed-two-five signatures, and 46 primary profiles. | `HighFourRecordedSignatures.lean`, `ClassificationArithmetic`, asserts exactly that the classified set is their union. The 39 mixed and 2 removed literals were compared entry by entry with the retained record; the 39 also equal `high-four44-mixed.json`. |
| Removed mixed-two-five omission words | `preflight.py`, 117–197, regenerates all six profiles (five with ten fours, one with eleven fours), then checks exact rational closure inequalities. The retained `mixed_two_five_check` gives those six words, `surviving_modes=0`, masses `77237/75600`, `233293/226800`, and gap `29/75600`. | `HighFourRemovedFiveWords.lean`, `RemovedFiveWordsArithmetic`, uses exactly the five ten-four words and the one eleven-four word listed in this record. The mathematical exclusion from those words is separate from their finite enumeration. |
| Primary profile inputs and roots | `preflight.py`, 238–255, calls the unbounded `int_deficits.pure_check` for each of the 46 profiles. The retained record reports 4,453,220 nodes; only profile 4 has roots, namely `136080` and `15482880`, with nine fours, support `[3,5,7]`, modes `[0,2,2]`, neutral count 6. | All 46 profile inputs were compared in order with `HighFourPrimaryProfiles.lean`. `HighFourPrimaryOriginalOutputs.lean`, 49–63, specifies this exceptional profile and exactly these root lists, using the original source search rather than its later stronger variant. |
| Exclusion of both primary roots | The same producer calls `gauss_divisors.verify_root(root,rank=44,fours=9)` and records `excluded`, with counts `(13,0,0)` and `(39,218,5092)`. Its source hash is `d38ad31d40a07e7fb2f6e3f69d620586ec65d90b5739c6f5ca86c0009ea766dc`, also identified in the recovered extension review. | These are the two exact `GaussDivisor.check` equalities in `HighFourPrimary.OriginalArithmetic`. The recovered review explains why the rank-44 fifth remaining slot and zero-padding closure were actually included. |
| Lower-rank envelope and native tables | `preflight.py`, 41–114, regenerates ranks 40–43, checks inclusion in the rank-44 envelope, and compares the actual native tables. The retained mixed counts are respectively 10, 16, 21, 30; all four `native_agreement` flags are true. Positive native roots are absent at 40, `[15482880]` at 41, and both roots at 42 and 43. | `HighFourLowerRankArithmetic.lean`, 38–56, specifies those inclusion, through-40, and native-table equalities as `OriginalLowerRankArithmetic`. The review independently compared the native tables at 41–44 with the retained mixed/positive sets. Smaller ranks are covered by the monotone rank-40 omission budget and rank-44 at-most budget, with ordinary zero-mask slots and zero padding as stated in the producer. |

Thus the external preprocessing facts used in the one-way argument are identifiable, completed outputs bound to the same frozen source as the workers. This is not a claim that inspecting the JSON proves the search-output equalities inside Lean. The classification and deficit programs still rely on their reviewed source correspondence and completed execution. The source-level mapping above leaves no unidentified finite input hidden behind the names `P44` and `Plo`; the stronger formal conjunction itself remains an explicit external arithmetic interface.

### 2. State invariant and a complete finite path

In `square44.cpp`, a node carries a sorted prefix, its lcm `L`, and the positive integral residual

\[
  E=L^2\left(1-\sum_{b\in\mathrm{prefix}}b^{-2}\right).
\]

For a child denominator `b`, lines 2057–2069 use
`g=gcd(b,L)`, `k=b/g`, `d=L/g`, and the exact update
`L'=L*k`, `E'=E*k*k-d*d`. The strict lower endpoint at line 2033 keeps the new residual positive. Every nonterminal descent consumes one nonunit label; the two-label tail is solved directly. The native interval is finite, and the exact continuations use the same finite interval at each step with unbounded integers. Thus following the actual next denominator gives a finite path; no inference from a bounded pilot is needed.

The adapter's square starts are `4 <= b <= isqrt(rank-2)` (`square.py`, 50–55), and the native seed loop is the same (`square44.cpp`, 2147–2150). The stronger endpoint `rank-2`, rather than just `b^2<rank`, is justified by the reciprocal mass equation including the positive vacuum term. The formal seed/path statements are `NativeSquareSourcePathNecessary.lean`, `native_square_source_seed_path` and `native_square_source_path_of_actual_prefix`. They assume the rank-44 and lower-rank preprocessing propositions and the mathematical hypotheses on the datum; they do not themselves verify the C++ binary.

### 3. Listing stop order and grouped planning

#### Stop order

The order at `square44.cpp`, 2027–2035, is significant:

1. Reject `high < last`.
2. In listing mode, report the prefix when two labels remain or the depth limit is reached.
3. Otherwise compute `low`, reject `low > high`, and possibly enter `pair_tail`.

The planner therefore may list a prefix whose worker later has no terminal output. That is harmless: its task is still completed. Moving the `low > high` test into the mathematical model of the listing stop would misdescribe this source. `NativeSquareSourcePath.lean`, 28–56, distinguishes `listingStop`, `headerPass`, and the full interval pass. `NativeSquareListingInvariant.lean`, 107 onward, gives the actual-data planning-frontier witness in that model.

#### Why the stack does not drop a subtree

`task()` (138–149) closes the stack to the longest common prefix with the next frontier key, then opens the new suffix and increments its leaf count. Recursive smooth generation is not numerically sorted, but DFS still finishes one child subtree before visiting another. The child denominators are distinct, so every child subtree is contiguous in the emitted frontier order.

`close_group()` (110–136) has precisely the required threshold behavior. A small child is deferred while its nonempty parent remains at most the cap. At the first crossing of the cap, all previous deferred children are emitted. The current small child is emitted separately. If the current child is too large, its own descendants have already been emitted. Once a subtree is overweight no ancestor can coalesce it. The final loop at 2152 closes every still-open group. Thus every frontier key is extended by a reported job prefix, with no need to assume sorted sibling order.

The literal model is `NativeSquarePlannerCloseGroup.lean`, 33–59 and `incorporate_correct`; the stack-to-tree correspondence is `NativeSquarePlannerTaskTree.lean`, `sourcePlannerRun_eq_postorder` (105) and `sourcePlannerRun_jobs_perm` (110). Coverage of each frontier key is `NativeSquarePlannerCoverage.lean`, `groupedJobs_cover` (50–74); sibling-order invariance is also proved there (97–120).

The current adapter uses depth 24 and cap 32 (`square.py`, 39–41, 87–92). It requires successful process exit, the exact `TASKS` count, and at rank 44 exactly 1,452 jobs; it rejects duplicate or overlapping prefixes (93–113). These are execution/accounting checks. The fact that a job list has size 1,452 alone would not prove coverage; the preceding source argument supplies that part. Reordering the accepted jobs by cost changes scheduling only.

### 4. Fixed prefixes, support forks, and width handoffs

Before the published worker key has been consumed, the only next candidate is its required next entry (`square44.cpp`, 2072–2075). The fourth-prime support fork is explicitly disabled until `prefix.size() >= fixed.size()` (1312–1329). This ordering prevents a support fork from silently changing the task assigned by the planner.

At a support fork, the known support contains the observed primes, the common structural primes and 2. If it has three primes, the code visits each allowed missing fourth prime with `p <= h+1`; an actual unseen prime requires at least `p-1` remaining active labels, so its branch occurs in this loop. If four primes are already forced but not all observed, the one forced support is entered. A support constraint is retained down the recursive subtree and reset after the fork. The literal modeled choices and their necessity are in `NativeSquareSupportBranchBits.lean`, 12–25 and 74–164.

The width decision occurs **before** multiplying the lcm: `L > lcm_limit/k` (2061) is exactly `L*k > lcm_limit` for positive `k`. A wide child is appended, subjected to the already justified `width_room` necessary tests, and handed off; it is not rejected because of its size. `width_room` (1220–1273) reads the parent lcm and the appended child separately, using the maximum of their prime valuations, which is the valuation of the new lcm. It need not compute that potentially wide lcm in a machine word.

`exact_task()` emits the **longer** of the current prefix and fixed worker key (151–165, especially 158). A handoff before the full fixed key has been reached therefore carries the entire key. Both prefixes lie on the same actual branch, so extending the shorter one by the fixed suffix is legitimate; the exact continuation replays all entries from scratch. `NativeSquareFixedPayload.lean`, `exact_square_complete_of_fixed_wide_payload` (93 onward), records this point explicitly.

Deduplication at line 156 is only active inside a fixed-support branch. Its key is the current prefix, and for a fixed worker the longer payload is determined by that prefix. The exact continuation receives no restricted support flag and searches all compatible continuations. Hence the first occurrence of a repeated prefix already covers what later support forks could contribute. `NativeSquareWideDedup.lean`, 68–89, proves the corresponding equality of payload and exact-output finite sets.

### 5. Complete child enumeration

The three native strategies at 2076–2084 have the same relevant child set after the shared callback:

| Strategy | Source reason for completeness |
| --- | --- |
| Short consecutive scan | It visits each integer in the inclusive interval and applies the exact smoothness sieve (238–254). |
| Cached smooth table | Prime exponents are generated independently, including exponent zero; a capped prime stops after exponent one (277–295). The sorted table is searched over the inclusive interval. The cap is already a necessary prime-denominator condition and is also enforced in the common callback (2041–2045). |
| Recursive smooth generation | Each prime is removed from `active` once and each exponent from zero to its maximal admissible value is explored (257–269). Unique factorization gives each supported integer once. The guard `product <= high/p` precedes multiplication. |

Whether the table cache already contains a key, or has reached its optional size threshold, therefore affects strategy/order only. `NativeSquareSourceStrategy.lean`, `MaskBounded.children_strategy_eq` (14 onward) and `nativeSquareSourcePath_iff_flexible` (132 onward), address precisely this dependence on cache history.

The Python iterator `engine/denominators.py`, 16–34, has the same exhaustive integer-scan/prime-exponent alternatives and uses arbitrary-precision integers. Its recursion has finite depth and finite exponent bounds. It has no arbitrary node or denominator ceiling.

### 6. Cache keys and optional cutoffs

#### Root families

`column_roots` (1074–1174) caches by first denominator, allowed prime mask, capped prime mask, seven/five choice, and three/six-witness shape. The fields do not overlap: masks have at most 13 bits, and callers bound the first denominator by 25,000 (or 500). The signed partial equation and last-divisor parametrization enumerate the relevant witness shapes. Work limits, intermediate lcms exceeding `2^52`, or final roots exceeding 64 bits set `complete=false`. Every caller uses an empty family to reject only when it is complete (1422, 1563, 1577); `possible_first` immediately accepts an incomplete family (1441).

`seven_completion` (1183–1215) similarly returns `true` if its root exceeds `2^60` or if the large sign list exceeds the optional budget. Its cache key includes `M`, the common witness, and the six-only flag. A budget exhaustion cannot supply an exclusion.

#### First-witness lower-bound cache

The cache at 1446–1461 includes the four-prime support, capped primes, `cross57`, whether the seven shape must be six signs, and `L`. The apparent omission of `cases.common` is safe: a root in this narrow family has exactly four primes and is supported within the fixed four-prime set, so its support equals that set and already contains `cases.common`. `compatible_seven` (1381–1390) depends on the prefix only through the two stored shape flags. It does not use the minimal-packet context.

A stored interval `[a,b]` certifies that the first acceptable table candidate at or after `a` is `b`, or that `b` is the first table candidate beyond the bounded scan. It can therefore return `b` for any requested lower endpoint inside that interval. When the scan stops beyond 25,000, it merely uses the next generated candidate as a lower bound; it has not excluded a candidate at or beyond that point.

The dereference at line 1458 deserves a proof, not an assumption that a vector must have another element. On every reachable narrow scan, 2 is present and uncapped. Thus the smooth table contains `2^15=32768`, beyond 25,000, and the iterator is not at `end`. `NativeSquareFirstScanSafety.lean`, `NativeSquareRuntimePrefix.first_scan_defined` (215 onward), derives this from runtime prefix invariants, including the case of initial runs of fives. `NativeSquareRuntimeCacheNormalization.lean`, 16–55, proves normalization for arbitrary cache histories, rather than just for an actual-data path.

#### Terminal divisors and bitmap

The divisor cache (298–324) is keyed only by `L`. This is sufficient: for every reachable prefix, the observed support is exactly the prime support of its lcm. The returned divisors are obtained by all prime-power choices and filtered only for the necessary two-prime degree condition. Eviction merely recomputes the same list. `NativeSquareRuntimeTerminalCache.lean`, 40–89, treats same-lcm support, divisor-loop equality, arbitrary warm-cache histories and eviction/replay.

The bitmap cache in `engine/prefilter.hpp`, 20–61, is an overestimate. For `L<2^31` it enumerates all divisor pairs and marks their `1+d^2+e^2` values divided by every admissible prime square power. It deliberately omits the coprimality restriction while building the bitmap. Hash collisions only set an extra bit; they cannot erase the bit corresponding to an actual tail. At `L>=2^31` the cache declines to reject. Its unsigned hash multiplication is intentional modular hashing, not an arithmetic approximation used in the Diophantine test.

### 7. Native last-pair coverage and emission

For the last two nonunit degrees, write `M=kL` and `d<=e`; the terminal equation is
`E*k*k = 1+d*d+e*e`, with `d,e` divisors of `L` and `gcd(k,10*d*e)=1`. A new support prime cannot first occur here, since it requires at least three distinct nonunit denominator classes. Thus `future=support` at line 380 retains the actual tail.

The narrow-interval solver (459–474) enumerates the actual next denominator `b=kL/e`; its gcd reduction recovers `k` and `e` uniquely, then tests the exact square `d^2`. The residue-64 screen contains every square. The wider solver (480–518) enumerates every supported `k` coprime to 10 below `sqrt((1+2L^2)/E)`, with a sharper bound when a prime dividing `k` removes its part from the degree divisor bound. For each `k`, it searches all divisors `e` between the bound expressing `d<=e` and the bound expressing the previous denominator/order constraints. The two thresholds at 475 and 478 select which complete algorithm runs.

The emitter (382–452) checks the complete pair and then forms `[1,d,e]` followed by every prefix degree in reverse order (410–415). Equal entries remain repeated entries. The final necessary column, packet, omission and gcd tests are the S20 rules; they are not an undocumented set conversion or a task-level deduplication. `NativeTerminalPairProgram.lean`, `native_terminal_pair_tail_has_actual_row`, records a permutation of the complete nonunit degree list with its vacuum. This is the multiset needed by `Represents`, not merely equality of distinct degrees.

### 8. Arbitrary-precision continuations

The dispatcher (`square.py`, 123–132) selects `exact_square44.complete` at rank 44 and the conservative legacy continuation below 44. Both validate that the handoff extends the fixed worker key, is sorted and positive, has an admissible length, and is smooth over the rank prime list; neither accepts a restricted native-support payload. Both replay the lcm/residual recurrence over the **entire** payload using Python integers.

For ranks below 44, `exact_square_legacy.py`, 39–80, retains the ordinary interval, packet condition and complete smooth recursion. The older high-four restrictions are deliberately limited to `rank<=40`; omitting the stronger rank-41–43 native restrictions adds branches and cannot lose actual data.

At rank 44, `exact_square44.py`, 177–293, ports the documented necessary rules. The relevant execution details are:

- The 39 high-four signatures are loaded from the frozen package input (21–30), and compatible supports are combined by **union** for candidate primes (202–214). The stronger width-room condition is used only when their common support already has four primes (215–216).
- `_width_room` uses the current exact lcm, whose valuations equal the maximum of parent and child valuations used in the native version (97–134). `_separated_three` stops making further separation deductions when its optional lcm limit is reached; it recomputes the initial bins from the full prefix, so no later contribution vanishes (46–95).
- Component mass is rounded upward, while the mixed-column cost is rounded downward before squaring (136–149, 180–188). This makes the rejection conservative.
- Prefix counts and component sums are increased before visiting a child and exactly restored after it (279–292).
- When every remaining label is a proper five-column witness, `b=5*z` with `z` smooth away from 5 and residue 1 or 4 is a complete parametrization of the required `v_5(b)=1` condition (272–278).
- At two labels, both future denominators are included in the final five-column check (250–263), before the full degree row is emitted (264–269).

There is no search timeout, node cap or lcm ceiling in either Python continuation. Optional diagnostics only count events. The current root relocation was checked above; it points to the supplied `arithmetic/high-four44-mixed.json` rather than to an external historical artifact.

### 9. Fast terminal optimization

`terminal_fast.py`, 25–78, changes order, not the solution set. Partition the scale `k` by its exact prime support `J`, excluding 2 and 5. Removing `J` from `L` gives `U`, and then `d,e|U` and `k<=sqrt((1+2U^2)/E)`. Writing `k=prod(J)*extra`, with `extra` smooth over `J`, visits every such scale. At least two primes remain outside `J` because each nonunit degree has at least two distinct prime factors. For `E=3 mod 8`, both degrees must be odd, so removing the two-part of `L` is safe.

The planning limit 128 is checked before the loop that emits any result (59–62). Exceeding it runs the complete reference terminal and returns; no partial optimized result list is treated as complete. The divisor interval at 66–67 combines `low<=kL/e<=high`, `d<=e` and `d>=6`, and the final square/divisibility tests are exact.

A bounded differential check compared the fast and reference result sets for 19,200 combinations: 15 stated lcms `(6,12,18,30,42,60,90,120,210,315,420,840,1260,2520,44100)`, `1<=E<=160`, four intervals `(1,65),(1,130),(7,250),(65,130)`, and both fixed-support choices, with primes `(2,3,5,7)`. All matched (189 solutions counted across these overlapping cases); instrumentation records 3,000 calls to the reference fallback during these comparisons. A further 320 cap-zero comparisons, with the optimization budget set to zero **in memory**, consist of 200 actual fallback entries and 120 early returns at the modulo-eight test (energy residues 0, 4, 7). All 320 result sets match. These bounded checks do not rerun the full census. The portable reproducer is `checks/source/terminal.py` and its result is `checks/results/terminal.json`. The new independent divisor-pair oracle in `checks/referee.py` also agrees on all 19,200 cases; `checks/results/referee.json` records its source and input identities.

### 10. Integer widths and conservative numerical guards

The native ceiling is `L<=2^58`; `U` is 64-bit unsigned and `Wide` is 128-bit unsigned (19–34). On a normally entered node every prefix denominator divides `L`, hence `last<=L`, and the residual satisfies `0<E<=L^2`. For any enumerated child, the initial upper bound gives
`E*b^2 <= (h+1/36)*L^2`, with `h<=43`. Consequently a child is less than `7L`, so it fits 64 bits even before the width decision. Also `E*k^2<=E*b^2<44L^2<2^122`; `d^2<=L^2`; and the strict lower endpoint makes the subtraction positive. On the bounded branch the division guard ensures `L*k<=2^58` before this product is evaluated in a word. These are precisely the families of assertions in `NativeSquareChildArithmetic.lean`, 35–89.

For interval/mass computations, `scaled_ll<=2^116`: the factor 256 is used only below `L=2^48`. Multiplication by at most `36h+1<=1549` remains below `2^127`. Reservation terms use positive denominators and upward rounding; slot totals are rejected if they exceed the remaining count before they can enter the residual upper-bound calculation. `NativeSquareMassWordBounds.lean`, 13–119, covers the corresponding selected numerator, charge, square and denominator bounds. These two Lean files expressly do **not** claim word safety of every unrelated source routine.

Additional concrete checks of the inspected execution routines were:

- Smooth products are guarded by division before multiplication. Divisor-enumeration products are divisors of `L` and hence at most `L`. Prime masks use only 13 bits; all `ctz/clz` calls are behind a nonzero mask/positive-denominator condition.
- Ordinary next-power floors are at most `41*L<2^64`; their squares fit `Wide`. The width-room routine uses `Wide` for a next power that may exceed a word, and casts it only while it is below the current (word-sized) child. Its eventual-height square is formed only in the branch where that power is at most the child (1253–1268).
- Clipped omission floors use `2^60` (1776–1838). The five-column residue loop has period at most five because the five-height is exactly 5 whenever the five column is present; the simultaneous five/seven loop has step 35 because both prime denominators are present. These loops therefore cannot walk unboundedly through word wraparound (1863–1870).
- `column_roots` keeps intermediate `W<=2^52`; its signed sum is bounded by the total coefficient charge (at most six) times `W/first`. The last signed numerator has magnitude at most `2W+1`, and the final root product is evaluated in `Wide` before its 64-bit check (1088–1173). `seven_completion` restricts `M<=2^60`, keeping its short signed sums inside 64-bit signed range (1183–1215).
- Component contributions use a `2^48` norm scale and at most 43 prefix labels. The mixed amplitude is at most `2^23`; its square, the count sum, and multiplication by a prime at most 41 fit 64 bits (520–591). Gauss-digit exact denominators/lattices are explicitly limited to `2^55`/`2^56`; the finite-state storage guard returns `true` on exhaustion (750–811). Rounded class masses are subtracted from the initial unit mass only once per class, and the prefix reciprocal mass remains below one.
- The terminal interval is bounded by `sqrt((2+1/36)L^2/E)<2L`. Hence its `E*k*k`, divisor squares, and `kL` fit `Wide`; the signed column sums have fewer than 44 terms with bounded coefficients, well inside signed 128 bits (334–518). The bitmap's smaller `L<2^31` guard makes `1+d^2+e^2` fit 64 bits (`prefilter.hpp`, 21–50).
- The fixed prime-quota array has 11 odd-prime columns (1812–1834); prime-table index 12 (prime 41) would produce the out-of-range column 11. That prime cannot enter the relevant reachable prefixes: first observing it requires at least 40 activity positions, hence a prefix of at most three previous denominators; at that depth reciprocal mass bounds give the next denominator below 8. The high-four tables contain no 41, and every support fork has `h<=23` and chooses a new prime only if `p<=h+1<=24` (1312–1318). This excludes the index on **all reachable nodes**, not only on the actual branch, so an earlier nonactual sibling cannot cause that out-of-bounds access. An actual datum also excludes that prime by the structural activity budget.
- Group-counter addition has an explicit overflow exception (117). Each newly opened frontier leaf is incremented once; grouping does not revisit a leaf. Native node/type wrap is an exception (1618, 444). For the unguarded output counters, the Python parser separately counts actual records with unbounded integers, so a wrapped trailer cannot pass its equality check. Successful partition/worker receipts, rather than elapsed time, are required.

The square-root routine corrects its floating initial estimate by exact `Wide` comparisons (209–214). The arguments used in these searches are bounded away from the `2^128` endpoint by the bounds above; thus the initial cast cannot encounter a rounded value `2^64`. No mathematical decision is left to floating-point rounding.

These bounds support the source review; they are not an assertion that every C++ operation has been verified in Lean or that arbitrary malformed caller inputs are supported. No machine-overflow failure affecting an actual branch was identified.

### 11. Completion and archive boundary

The normal task modes are `--tasks-cost` and `--prefix`. The 400,000-node pilot limit is enabled only by `--refine-cost` (1619, 2137–2143); it throws and returns status 75 rather than producing a successful receipt (2158–2160). Source exceptions and output failures also return nonzero status. The final success trailer is written only after the groups and output buffers have been flushed (2152–2157).

At the driver boundary, `run.py`, 158–290, parses complete records, exhausts each exact generator synchronously, records every emitted raw row including those rejected by terminal tests, and requires exit status zero plus exact agreement with the native `DONE` counts. The classifier supplies each record's reason before the record is written; it does not discard that record. A completed receipt is not written for an interrupted continuation. The final collection, source-manifest validation and equality with the supplied archive are covered by the independent driver/collection review; this square review does not infer them from a successful native invocation alone.

Combining the steps gives the required actual-data chain: the true denominator list has a permitted start and survives the necessary rules; finite child enumeration reaches a listing frontier; stack grouping assigns a compatible job; the fixed worker either emits its complete degree multiset or hands a compatible full prefix to an exhaustive exact continuation; the completed driver records that emitted row; the checked final collection places its representation in the archive. Mathematical exclusion of the resulting archive row then uses the existing elementary endpoint. There is no appeal in this chain to the unproved stronger assertion that all abstractly accepted arithmetic leaves are archived.

### Remaining qualifications

No unresolved square execution defect was found. The remaining external trust boundary consists of the source-to-model correspondence just reviewed, the separate finite structural preflight checks, the successful complete execution/collection receipts, and ordinary interpreter/compiler/runtime correctness. These must remain described as external computation, not as a closed Lean proof of `SpecializedCoverage`. No native source, Python producer, Lean module or manuscript was changed during this execution review.
