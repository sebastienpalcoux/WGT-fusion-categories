# Reviewing the proof through rank 77

Start with the [classification table](Perfect.pdf#page=1) and the [exhaustion argument](Perfect.pdf#page=73). The latter traces each possibility back to an earlier result. Page references below are for the supplied PDF.

## From a category to a group

| Question | Proof | Independent check or dependency |
| --- | --- | --- |
| Why does every nontrivial example have a unique minimal subcategory $\operatorname{Rep}(G)$? | [Theorem 2.1, pp. 3–6](Perfect.pdf#page=3) | [Theorem A of the rank manuscript](https://github.com/sebastienpalcoux/WGT-fusion-categories/blob/30a7dee50f0fa43f508dbd8d9617a4fa9f3df0b2/papers/rank-bounds/rank78/Rank-78.pdf) excludes a simple modular category of rank at most 77. |
| Why can we compare fixed neutral labels with a homogeneous component? | [Lemmas 2.2–2.4, pp. 4–7](Perfect.pdf#page=4) | Cyclic gauging, the electric character action on the modular representation and a character norm. |
| Why only nine simple groups? | [Proposition 3.1, pp. 7–9](Perfect.pdf#page=7) | The classification of finite simple groups and the bounds in the proof reduce to ordinary table data. [GAP instructions](companion/GROUPS.md) describe the 64 table checks. |

Here $G$ acts on simple labels of the neutral component $\mathcal B$. The homomorphism to their permutation group is trivial or injective by simplicity. A trivial permutation action can still have a nontrivial stabilizer multiplier.

## What happens for each group?

| Group | Outcome | Where to look |
| --- | --- | --- |
| $M_{11}$ and $L_3(4)$ | Excluded | [Lemma 3.2](Perfect.pdf#page=9) and [Proposition 4.1](Perfect.pdf#page=10) |
| $L_2(8),L_2(11),L_2(13),A_7$ | Only twisted doubles, contributing 46, 30, 42 and 12 classes | [Sections 5–7](Perfect.pdf#page=12) for exhaustion and [Section 8](Perfect.pdf#page=18) for cohomology and automorphism orbits |
| $A_5,L_2(7),A_6$ with every neutral label fixed | 54 twisted doubles and 60 semion centralizers | [Theorem 9.1](Perfect.pdf#page=19) |
| The same three groups with a faithful action | Only $A_5$ survives. The 54 classes are the three rows of Theorem 15.3. | [Rank identities](Perfect.pdf#page=22), [neutral invertibles](Perfect.pdf#page=23), [gaugings](Perfect.pdf#page=48), and [perfect neutral categories](Perfect.pdf#page=51) |

These counts total $130+54+60+54=298$. The first three summands are group-theoretical, as shown on [page 73](Perfect.pdf#page=73). The fourth summand gives the weakly group-theoretical examples which fail to be group-theoretical.

## Faithful actions

**A nontrivial neutral invertible.** [Theorem 11.1](Perfect.pdf#page=23) handles $A_6$. For $L_2(7)$ use [Propositions 12.1 and 12.4](Perfect.pdf#page=28). For $A_5$, [Section 13](Perfect.pdf#page=33) reduces to two four-dimensional binary modules. [Section 14](Perfect.pdf#page=38) treats the transitive module. The checks of [subgroup fixed counts](companion/subgroups.txt) and [split affine groups](companion/affine.txt) use explicit permutations. The treatment of nonsplit extensions and the projective multipliers is in the proof.

**The rank-74 construction.** [Theorem 15.3](Perfect.pdf#page=49) constructs a crossed extension by pairing equal grades and proves the equivalence count. For each of the two possible fixed semions the 30 parameters have six fixed points under the outer involution, giving 18 orbits. The signs are distinct under braided equivalence. The rank is $22+8+24+10+10=74$.

**No nontrivial neutral invertible.** [Section 16](Perfect.pdf#page=51) reduces to a perfect neutral category of even square dimension for $G=A_5$. [Section 17](Perfect.pdf#page=57) analyzes the modular operators of cyclic gaugings. [Lemma 18.1](Perfect.pdf#page=60) then separates the cases according to the number $n_3$ of neutral labels fixed by an element of order three.

| Condition | Possible $n_3$ | Exclusion |
| --- | --- | --- |
| $3\mid\operatorname{FPdim}(\mathcal B)$ | 8, 9, 10, 11 | [Proposition 18.5](Perfect.pdf#page=62), [Proposition 18.6](Perfect.pdf#page=65) and [Proposition 18.7](Perfect.pdf#page=67) |
| $3\nmid\operatorname{FPdim}(\mathcal B)$ | 1, 4, 7 | [Proposition 18.8](Perfect.pdf#page=68) |

[Orbit and denominator output](companion/profiles.txt) records the intermediate lists. In the last case the isolated-prime argument uses two integer tests. The proof on [pages 70–71](Perfect.pdf#page=70) bounds the effect of every omitted term. The [projection output](companion/projection.txt) counts 24,255, 3,093 and 1,592 tuples in the three nonempty rows, all excluded. The argument for an edge in the twist graph continues on [pages 71–72](Perfect.pdf#page=71).

## Checking the list

[Appendix A](Perfect.pdf#page=74) explains the twelve nontrivial dimension multisets and the coordinates on the classes. The [census](companion/census.csv) has one row per braided class. The [dimension data](companion/types.csv) have one row per degree for each pair of rank and global dimension. The [verification instructions](README.md#reproducing-the-checks) distinguish the finite checks from their mathematical inputs.
