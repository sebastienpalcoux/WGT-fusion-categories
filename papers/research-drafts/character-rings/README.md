# Categorifications of the character rings of non-abelian finite simple groups

**Sébastien Palcoux** · Research draft · 154 pages

[Read the paper](CharacterRings.pdf) · [LaTeX source](CharacterRings.tex) · [Verification guide](verification/README.md) · [Recorded output](verification/checks/expected.txt) · [All manuscripts](../../README.md)

For a non-abelian finite simple group $G$, does the character ring $\operatorname{ch}(G)$ with its basis of irreducible characters determine the category of complex representations up to tensor equivalence?

Theorem 1.1 answers this question for the groups below. A complex fusion category $\mathcal C$ with a based-ring isomorphism $K_0(\mathcal C)\cong\operatorname{ch}(G)$ is tensor equivalent to $\operatorname{Rep}_{\mathbb C}(G)$. The theorem assumes neither a braiding nor a fiber functor. Conjecture 1.2 asks for the same conclusion for every non-abelian finite simple group.

## How this relates to weak group-theoreticity

By Proposition 2.1, a counterexample to Conjecture 1.2 would be an integral fusion category that is not weakly group-theoretical. Its Drinfeld center would be a non-pointed simple integral modular category of dimension $|G|^2$. This connects the [WGT problem](../../../README.md) to the character tables of individual groups.

## Finding a proof

Here $q$ is a prime power. Theorem 1.1 and Conjecture 1.2 are on page 2. Section 1.4 describes the remaining cases.

| Groups | Sections |
| --- | --- |
| $\operatorname{PSL}_2(q)$ for $q\ge 4$ and the Suzuki groups ${}^2B_2(2^{2a+1})$ for $a\ge 1$ | 3 |
| $\operatorname{PSL}_3(q)$, $\operatorname{PSU}_3(q)$ and $\operatorname{PSp}_4(q)$ for $q\ge 3$ under the torus condition in Theorem 1.1(4) | 4–8 |
| $\operatorname{Sp}_6(2)$, $\operatorname{PSU}_4(3)$, $G_2(3)$, $\operatorname{PSL}_4(3)$, $\operatorname{PSL}_5(2)$ and the Tits group | 9 and 11 |
| $\operatorname{PSL}_n(q)$ for $n\ge 1280$ | 20–22 |
| $A_n$ for $n\ge 5$ | 3 for $A_5,A_6$ and 24 for $n\ge 7$ |
| $\operatorname{PSp}_{2n}(3)$ for $n\ge 2$ and $\operatorname{PSU}_n(2)$ for $n\ge 4$ | 23–25 |
| All 26 sporadic groups | The table on page 151 points to each proof in Sections 10–19 and 24–31. |

One method uses character values and local modular actions to rule out simplicity of the center. The other constructs a single involution on the tensor square of a simple object. Section 23 explains why the braid relation and a trace condition on this involution suffice for recognition.

## Reproducing the calculations

The [case index](verification/README.md#guide-to-the-calculations) links each section to its programs and specifies the inputs. Section 32 explains which steps use computer algebra. The PDF links directly to the [fixed calculation files at `4b5d0dd0`](https://github.com/sebastienpalcoux/WGT-fusion-categories/tree/4b5d0dd00d666a2cc253533e9c31685ac922ba40/papers/research-drafts/character-rings/verification). The [driver](verification/checks/verify.py) runs all 21 programs. The checks cover the stated finite computations. The proofs of the categorical reductions are in the paper.

To verify the files from this directory, run `sha256sum -c SHA256SUMS`. To rebuild the paper with TeX Live, run `pdflatex -no-shell-escape -halt-on-error CharacterRings.tex` three times. The bibliography is in the source.

GPT-6.3 Astra assisted with the research and preparation of this manuscript. Complete human verification is pending.
