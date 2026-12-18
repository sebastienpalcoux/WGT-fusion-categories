# Dimension bounds

[Overview](../README.md) · [All manuscripts](README.md) · [Rank bounds](../rank/README.md) · [Verification](../VERIFICATION.md) · [Versions and citations](VERSIONS.md)

The dimension investigation asks how small a weakly integral fusion category can be if it is not weakly group-theoretical.

## The current bound 216,000²

Write $Q(n)$ for the largest square-full divisor of $n$, formed by retaining the entire power of each prime occurring at least twice. Every weakly integral braided fusion category of dimension $n$ with $Q(n)<216000^2=46{,}656{,}000{,}000$ is weakly group-theoretical. This includes all dimensions $n<216000^2$ and gives dimension at least $216000^2$ for a non-pointed simple integral modular category. The Drinfeld center gives weak group-theoreticity for every weakly integral fusion category of dimension below **216,000**.

Corollary B gives a more precise statement. For $1\le n<300{,}000$, the theorem covers both arbitrary weakly integral fusion categories of dimension $n$ and braided ones of dimension $n^2$, with only five possible exceptions for $n$.

$$
216{,}000,\quad 217{,}800,\quad 264{,}600,\quad 270{,}000,\quad 296{,}352.
$$

## Infinite families

The [families paper](research-drafts/dimension-families/Families.pdf) gives weak group-theoreticity for braided categories of dimension dividing $p^a q^b r^4$, with three distinct primes and any nonnegative $a,b$. The same assertion for arbitrary fusion categories holds with $r^2$ in place of $r^4$, by taking Drinfeld centers. Section 2.4 records 17 simultaneous exponent bounds on the three small prime supports. Section 3 treats four or more repeated primes.

The [families guide](research-drafts/dimension-families/README.md) links the source and the tables for varying an exponent, adjoining a prime, and replacing a prime.

The [cube-free theorem of Azzouz, Burciu, Dong and Palcoux](https://hexagonmath.org/2612.01778v1) gives WGT for braided fusion categories of cube-free dimension, with no restriction on the number of primes. Every fusion category of square-free dimension is solvable, and every integral one is group-theoretical.

Theorem 46.108 of the [dimension paper](research-drafts/dimension-216000/Dimension.pdf) allows one to adjoin a new odd prime to any square-full base below the strict bound, with arbitrary exponent, outside a finite list depending on the base. Every prime on such a list is at most 26,083. The [lookup guide](research-drafts/dimension-216000/START-HERE.md) explains how to obtain the list for a given base.

Sharper thresholds hold for some factorizations. For example, $176400^2=2^8\cdot3^4\cdot5^4\cdot7^4$ and the families formed by replacing either $5^4$ or $7^4$ by any power of a prime at least 37 are covered. Sections 46–48 discuss the family bounds and the ordinary case at $216000^2$.

[Dimension paper](research-drafts/dimension-216000/Dimension.pdf) · [TeX](research-drafts/dimension-216000/Dimension.tex) · [Guide](research-drafts/dimension-216000/START-HERE.md) · [Verification files](research-drafts/dimension-216000/verification) · [Open cases](research-drafts/dimension-216000/OPEN-CASES.md)

## Focused proofs

### The dimension bound 5400²

**Weakly integral braided fusion categories below dimension 5400²** — 29 pages. Every weakly integral braided fusion category of Frobenius–Perron dimension strictly below $5400^2=29,160,000$ is weakly group-theoretical. Applying the theorem to the Drinfeld center gives the bound **5400** without a braiding assumption.

[PDF](Below_5400_squared.pdf) · [TeX source](Below_5400_squared.tex)

### The three-prime family

**Braided fusion categories with dimension dividing p⁶q⁶r⁴** — 47 pages. This paper proves weak group-theoreticity at proper divisors and gives necessary conditions for an obstruction at the full dimension. The [families paper](research-drafts/dimension-families/Families.pdf) settles the entire family and proves solvability for its odd-dimensional members. This includes $2^6 3^6 5^4=5400^2$ in the WGT result and $5^6 7^6 23^4=22{,}680{,}875^2$ in the solvability result.

[PDF](three-prime-dimensions/three_prime_dimensions.pdf) · [TeX source](three-prime-dimensions/three_prime_dimensions.tex) · [Paper guide](three-prime-dimensions/README.md) · [Supporting checks](three-prime-dimensions/verification/README.md)

Both focused proofs are computer-free. The bounded arithmetic checks attached to the three-prime paper are supplementary checks outside its proof.

## Broader sources

| Source | How it complements the focused papers |
| --- | --- |
| [252-page project manuscript](Manuscript.pdf) · [TeX](Manuscript.tex) · [Hexagon v3](https://hexagonmath.org/2611.00233v3) | A broader catalogue of prime-exponent families, square-full dimension bounds, rank results and decomposition theorems. Its original computations have a [dedicated guide](../certificates/README.md). |
| [423-page three-prime research draft](research-drafts/p6q6r4/p6q6r4_manuscript.pdf) · [TeX](research-drafts/p6q6r4/p6q6r4_manuscript.tex) | The detailed investigation of $p^6q^6r^4$, including theoretical restrictions at the then-open $5400^2$ endpoint and numerical claims whose additional coverage requirements are stated explicitly. Its [compact companion](research-drafts/p6q6r4/README.md) reproduces specified bounded checks. |

The 47-page paper presents results from the joint Burciu–Dong–Palcoux project in a shorter, self-contained form. The [research guide](research-drafts/README.md) explains the role of the longer texts.

## The frontier

At **216,000²**, the positive quotient is excluded. The restrictions in the ordinary case reduce it to a reflected problem with both label sets nonempty. Matrix generation finished for five of 64 parts of that problem, and the final degree checks remain incomplete. [Open cases and saved records](research-drafts/dimension-216000/OPEN-CASES.md)

For exact theorem and page references, consult the [version guide](VERSIONS.md). The [verification map](../VERIFICATION.md) separates the original project's computations from the compact three-prime checks.
