<a id="investigating-the-weakly-group-theoretical-problem-for-fusion-categories"></a>
<a id="wgt-for-fusion-categories"></a>
<a id="weak-group-theoreticity-and-rank-bounds"></a>

# Weakly group-theoretical fusion categories

**Sebastian Burciu, Jingcheng Dong and Sébastien Palcoux**

**Is every weakly integral fusion category weakly group-theoretical (WGT)?** We study how small a counterexample could be and whether a non-pointed simple integral modular category can exist. All categories are over ℂ.

<a id="where-to-start"></a>

**[Read the 11-page overview](papers/Overview.pdf)** · [LaTeX](papers/Overview.tex) · [What changed on 18 December 2026](papers/overview-revision-notes.md)

**Companion drafts** · [Perfect categories through rank 77](papers/rank-bounds/perfect77/Perfect.pdf) · [Infinite families of dimensions](papers/research-drafts/dimension-families/Families.pdf)

The overview and both drafts await human verification.

## Character rings of non-abelian finite simple groups

**Does the character ring $\operatorname{ch}(G)$ with its basis of irreducible characters determine the tensor category of complex representations of $G$?** A new draft by Sébastien Palcoux gives an affirmative answer for $A_n$ with $n\ge 5$, all 26 sporadic groups and several families of Lie type. The Drinfeld center of a counterexample would be a non-pointed simple integral modular category.

**[Read the 154-page draft](papers/research-drafts/character-rings/CharacterRings.pdf)** · [LaTeX](papers/research-drafts/character-rings/CharacterRings.tex) · [Find a group](papers/research-drafts/character-rings/README.md#finding-a-proof) · [21 verification programs](papers/research-drafts/character-rings/verification/README.md) · Human verification pending.

## Dimension bounds

Every weakly integral fusion category of Frobenius–Perron dimension **below 216,000** is WGT.

With a braiding, the bound rises to **216,000² = 46,656,000,000**. More generally, a weakly integral braided category of dimension $D$ is WGT whenever $Q(D)<216{,}000^2$. The largest square-full divisor $Q(D)$ retains the full power of each prime that occurs at least twice in $D$.

The first open dimensions are **216,000** without a braiding assumption and **216,000²** with one.

For distinct primes $p,q,r$ and nonnegative integers $a,b$, the [families paper](papers/research-drafts/dimension-families/README.md) gives WGT for braided fusion categories of dimension dividing $p^a q^b r^4$. For arbitrary fusion categories the corresponding family is $p^a q^b r^2$. The [cube-free theorem](https://hexagonmath.org/2612.01778v1) covers braided fusion categories with any number of prime divisors when every exponent is at most two.

[Dimension paper](papers/research-drafts/dimension-216000/Dimension.pdf) · [Dimension lookup](papers/research-drafts/dimension-216000/START-HERE.md) · [Open case](papers/research-drafts/dimension-216000/OPEN-CASES.md)

## Rank bounds

A **non-pointed simple integral modular category** would have dimension at least $216{,}000^2$ and rank at least **78**. The rank counts isomorphism classes of simple objects.

| Dimension | Rank if square | Rank if nonsquare | Proof |
| --- | ---: | ---: | --- |
| Even | **≥ 78** | **≥ 79** | [General rank paper](papers/rank-bounds/rank78/Rank-78.pdf) |
| Odd | **≥ 217** | **≥ 219** | [Odd-dimensional bounds](papers/rank-bounds/full/Rank-modular-data.pdf) |

Only an even square dimension could realize rank **78**.

[Census and proof guide](papers/rank-bounds/rank78/Proof-guide.md) · [Open case](papers/rank-bounds/rank78/OPEN-CASES.md)

<a id="research-approach-and-open-frontiers"></a>
<a id="three-prime-arithmetic-frontier"></a>

<a id="classification-and-structure"></a>

## Perfect modular categories through rank 77

A fusion category is perfect if its only invertible simple object is the unit. Up to braided equivalence, the classification gives **298 nontrivial perfect weakly integral modular categories** through rank 77. All are integral and WGT. Exactly 244 are group-theoretical. The remaining 54 are $A_5$-gaugings at ranks 44 and 74.

| Rank | 22 | 32 | 37 | 44 | 57 | 58 | 68 | 74 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Classes | 18 | 12 | 36 | 42 | 24 | 30 | 23 | 113 |

[Proof guide](papers/rank-bounds/perfect77/Proof-guide.md) · [Class census](papers/rank-bounds/perfect77/companion/census.csv) · [Simple dimensions](papers/rank-bounds/perfect77/companion/types.csv) · [Verification](papers/rank-bounds/perfect77/README.md)

<a id="short-self-contained-proofs"></a>
<a id="focused-rank-45-revision"></a>
<a id="broader-research-manuscripts"></a>
<a id="code-data-and-references"></a>

---

[Manuscript catalogue](papers/README.md) · [Decomposition results](papers/README.md#broader-research-manuscripts) · [Code, data and certificates](VERIFICATION.md) · [Earlier bounds and editions](papers/README.md#earlier-bounds-and-editions) · [Versions and citations](papers/VERSIONS.md)
