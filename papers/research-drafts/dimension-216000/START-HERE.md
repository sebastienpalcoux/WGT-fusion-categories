# Dimension bounds for weak group-theoreticity

The [research draft](Dimension.pdf) and [source](Dimension.tex) propose weak group-theoreticity for every weakly integral braided fusion category of dimension n with Q(n) < 46,656,000,000. Here Q(n) is its largest square-full divisor. Keep the whole prime power at every prime of exponent at least two, and drop the other primes. By the center construction the result implies weak group-theoreticity for arbitrary weakly integral fusion categories of dimension below 216,000.

**176,400² is excluded.** The old tests left the ordinary case open, including after checking all 511 proper square-full divisors. The earlier arguments in this audit leave the pair 5, 7 at the required powers unresolved. The new proof of Theorem 39.141 uses both primes. Its last three assignments in the negative ternary branch would each require 196 to divide 42.

**216,000² remains open in this release.** All 431 proper square-full divisors and the positive quotient at the endpoint are excluded. Only an ordinary table could realize a minimal obstruction here. Section 47 gives further necessary conditions on its neutral orbits and degrees. No example is known from the calculation.

See the [open-case note](OPEN-CASES.md) and [Section 48 on page 886](Dimension.pdf#page=886) for the exact stopping point. The rank investigation has a separate manuscript. No unfinished calculation is used to infer the strict dimension bound.

To typeset the manuscript, run `pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error Dimension.tex` three times in this folder using a full TeX Live installation. The PDF is included. Integrity and typesetting checks do not require running the searches.

## Which generalizations are proved?

Start with the table and the two results on pages 878–881 in Section 46.52. A minimal obstruction is a dimension M at which the claim fails with every proper divisor already excluded. It must be square-full. The ordinary table uses Δ = M, and the positive quotient uses Δ = M/2. Every exclusion below includes all divisors and permits a square-free factor coprime to the displayed primes.


The audit includes every one of the 464,062 square-full integers below the endpoint, counting 1. The four integers left by the earlier arguments all have new proofs. The family examples in this table are unconditional. The letters p and r denote primes and exponents can be any nonnegative integers unless specified.

| Earlier gap | New exclusion | Selected extensions |
|---|---|---|
| 176,400² = 2⁸ 3⁴ 5⁴ 7⁴ | Theorem 39.141 | Adjoin p² for p > 7, or any power of p for p > 379. Replace either 5⁴ or 7⁴ by any power of p for p ≥ 37. |
| 12 × 54,000² = 2¹⁰ 3⁷ 5⁶ | Theorem 38.92 | Adjoin p² for p > 5 or p³ for p ≥ 17. Replacing 5⁶ by any power of p works for p > 137. |
| 5 × 88,200² = 2⁶ 3⁴ 5⁵ 7⁴ | Theorem 40.17 | Adjoin p² for p > 7. Replace 5⁵ by any power of p for p ≥ 37 or 7⁴ by any power of p for p > 97. |
| 15 × 54,000² = 2⁸ 3⁷ 5⁷ | Theorem 41.8 | All 2⁹ 3⁷ rᶜ p² with c unrestricted and p,r distinct above 3. |

The examples use 43.53, 46.59, 46.60, 43.56, 46.40, 43.57, 43.58 and 46.108. In particular Theorem 46.60 gives a two-prime extension of the first row with an initial list of 83 exceptional ordered pairs. Theorems 46.83 and 46.84 remove four of these, leaving 79. Corollary 46.106 allows 2⁹ 3⁷ pᶜ qᵈ when p and q are distinct primes above 3 and min(c,d) ≤ 2.


### How to interpret the word “largest”

The proof tests two different kinds of change.

* **Changing exponents.** For every subset of the original primes we test whether all its exponents can vary independently from zero upward while the remaining exponents stay within their original caps. The [exponent index](verification/dimension/continuation/families/rays.tsv.gz) retains all inclusion-maximal subsets certified by this procedure. A row with multiple subsets gives separate conclusions. Taking their union requires another proof. Proposition 46.107 gives the algorithm and the thirteen nonunit rows where the original index frees no exponent. The later theorems in Section 46.53 cover five of those rows, raising the count from 464,048 to at least 464,053. Eight rows remain in that comparison. On the three small supports in Proposition 43.10, the [maximal boxes](verification/dimension/continuation/three/boxes.csv) give more detail on combinations of finite and infinite caps.
* **Changing primes.** The [exception index](verification/dimension/continuation/families/exceptions.tsv.gz) gives a finite list E(A) of odd primes for each base A. Every power of any new odd prime outside E(A) is allowed. To replace one prime power, first delete it, then apply this test to the reduced base. Theorem 46.108 proves this for all rows, including the thirteen just mentioned. Every list lies below or at 26,083, and 433,584 lists are empty. Corollary 43.52 gives a separate, iterable extension.

At 176,400² the first test frees no existing exponent. In the second test, for either replacement of 5⁴ or 7⁴, the only unresolved primes distinct from 2, 3, 5, 7 are 11, 13, 17, 19, 23, 29 and 31. Keeping all four original factors and adjoining another prime gives 71 exceptions to the unrestricted-exponent test. A listed prime may admit separate proofs for some or all powers.


The numerical domain and subset searches are exhaustive for the tests in the original completed tables. The additional family proofs are reported separately. This does not show that the resulting families are maximal among all possible theorems. The extensions can be incomparable. An unresolved prime or exponent gives no evidence of existence by itself.

## Look up a dimension

The lookup reads the completed tables and identifies the subsequent improvements separately. Run from the extracted directory. The input range is 1 through 216,000² inclusive. The usual report gives the references with printed pages, possible unrestricted exponents and the additional or replacement primes. Add `--exceptions` to show even long lists. Use `--divisors` for the coverage of each square-full divisor of the input.

```sh
python3 -B lookup.py 31116960000
python3 -B lookup.py 31116960000 --exceptions
python3 -B lookup.py 46656000000
python3 -B lookup.py 46656000000 --divisors > divisors.tsv
```

The [proof ledger](verification/dimension/continuation/families/ledger.tsv.gz) has the previous and current sufficient proof routes for each table. It includes elementary impossibility checks. Dotted suffixes distinguish cases. The column U is an earlier estimate and is superseded for this search by the [prime ceiling](verification/dimension/continuation/families/fresh.tsv.gz) and the exception index. See the [coverage summary](verification/dimension/continuation/families/ledger.log) and [result index](rules.tsv).

At 216,000² replacing a factor first gives an unconditional result outside the listed exceptions. Keeping the whole number and adjoining p² for p > 5, p³ for p ≥ 17, or every power of p for p > 960 leaves only the original ordinary case at 216,000². These are reductions to the endpoint. See 44.22, 44.25, 46.40 and 46.15.


## Verification files

Use Linux, Python 3.10 or later with assertions enabled, a C++20 compiler named g++ supporting signed 128-bit integers, and writable temporary space. The lookup itself uses only the Python standard library.

```sh
sha256sum --quiet -c SHA256SUMS
unset PYTHONOPTIMIZE
python3 -B verification/dimension/continuation/replay.py --part symbolic
python3 -B verification/inline.py
```

The example replays the symbolic family calculations in temporary directories. Running `replay.py` without a part selection includes the lengthy extended runs. The `families` and `indices` parts check the four divisor and family tables by comparing decompressed rows. The [run transcript](family-replay12.txt) records all 83 matched references of the earlier completed audit. The later section `--part extended` has its own [partial replay log](verification/dimension/continuation/extended/extend-replay.log). The separate endpoint calculation is described in [OPEN-CASES.md](OPEN-CASES.md). To check individual parts use `--part families` for the initial ledger, `--part symbolic` and `--part fourth` for the new family calculations, or `--part indices` for the three additional indices. The inline verifier checks the manuscript digest and the collection of 29 verbatim blocks, with adjustments for examples and command lines. All 29 are unchanged from the completed audit. Its [printed calculations](verification/printed.txt) are archived.

The fresh-prime generator includes the upper endpoint, in particular at 97 and 193. A preliminary version omitted these equality cases in 41 rows. The supplied tables and lookup use the corrected version.

For the earlier calculations see the [inherited verification guide](verification/dimension/README.md). This release relies on the earlier results as inputs. Two corrections in the inherited proofs concern the singleton at degree 252 in Lemma 31.14 and the second witness triple (2,4,2) in Theorem 27.8. Transcript agreement checks the finite calculations. The mathematical reductions remain subject to independent review.

