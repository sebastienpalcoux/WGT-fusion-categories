# Families with four or more dimension primes

The proofs and runnable checks in this folder supplement the original Dimension.tex. All statements about tables use the same divisibility-minimal obstruction and the same full and positive conventions as that paper. Numbering below refers to TeX labels. Original files stay untouched.

## Coverage inherited from the archive

Write Δ=M for an ordinary obstruction and Δ=M/2 for a positive one. Both are square-full and have the same prime support as M. The former frontier M=176400² has valuations (8,4,4,4) on (2,3,5,7), or (7,4,4,4) in positive Δ. The latter is excluded by p7:exclude. The ordinary nonreal case is excluded by o8:real. None of the supplied earlier family exclusions establishes the ordinary real case. In particular the high dyadic operator in the real case need not satisfy four:quarters or the small neutral compression used in o8:real.

- red:four2 excludes dyadic valuation two for any support, and valuation three up to five primes. New fam:dyadic-three removes the support restriction altogether.
- red:no4sq excludes any odd valuation two with support of size at least four and M<300000². Its constraints are valid at larger arguments, while its finite enumeration stops there. New fam:trace and fam:project give a separate unrestricted-prime projection, and fam:hereditary is an actual WGT statement about arbitrary multiples by a disjoint square-free factor.
- Four primes and at least one odd exact cube. Two odd cubes are impossible by the first paragraph of red:no4cube irrespective of the other exponents. For one odd cube p and the remaining three primes q,r,s, every degree contains at least two of q,r,s. In odd dimension this follows at once from red:cube. When two occurs use the defect-one argument of red:no4cube at p. Dyadic valuation four in either table and five in an ordinary table are excluded there without a size bound. Odd valuations two or three among q,r,s are excluded by prime avoidance at such a prime. An odd fourth power is excluded by new:paircondition and ternary fifth power by prop:three-three-five. New fam:quintic also excludes a fifth power at the least of q,r,s when they are all odd, at five whenever q,r,s are all odd, and at seven if five and a larger prime complete that odd triple. The remaining step in red:no4cube is a size comparison at 216000².
- At dyadic valuation four red:no4four used the cutoff 300000² only to get seven degree caps. New fam:dyadic-caps spells out those caps with arbitrary allowed odd parts. In the ordinary case red:no4five has no size bound and forces every nonunit to have at least two of the three odd primes. Hence the same pair and quintic exclusions apply regardless of the other valuations. The positive case four:positive extends to all seven degree caps by fam:dyadic-caps. The ordinary nonreal exclusion four:nonreal at dyadic valuation six also extends to these caps, with nonreality interpreted after the rephasing in core:hecke.
- For at least five primes, new:fiveall uses the numerical bound 216000² to isolate two ordinary products with dyadic valuation four. New fam:four-of-eight handles both and all ordinary supports 2,p,q,r,s with at least three odd cubes, no restriction on the remaining exponent. Its more general form works with additional dimension primes if at least three of the chosen four divide every nonunit degree in the dyadic principal block.
- After these reductions, dim:shortlist uses the strict bound 216000². Through that former frontier only M=j·88200² with j=1,2,3,4 need separate ordinary arguments. For j=1,2 use four:jointlow, four:no12, new:exclude36 and for j=3 use ot:exclude. Positive j=1,3 are covered by four:positive, j=2 by p6:positive, j=4 by p7:exclude. The ordinary joint-low proof uses the fifth and seventh exponents four, the ternary fourth power and small dyadic valuations. The valuation-eight endpoint admits denominator or degree patterns with a larger dyadic part and has its own branch in the manuscript. The odd-ternary argument instead requires ternary valuation five, so does not apply at that former frontier.
- The square-root corollary under 300000 is a separate count using divisibility of the root by the ceilings of half the obstruction exponents. In its four-prime part it uses red:no4sq, the cube restrictions and red:no4four to force 88200 or 217800 as a divisor of the root. The former frontier is a multiple of 88200 and so survives that filter.

## Extensions verified in the continuation

The following six groups of results appear in Section 43 of the integrated manuscript. Their original filenames identify the groups here.

1. family-many.tex adds the original caps, quintic test and projection. The projection now covers N=432 as well. In particular it treats all four-prime minimal obstructions with Δ=2^a 3^b p² t^c, a≤9, b≤7 and arbitrary distinct p,t>3 with c unrestricted.
2. replacements.tex treats a=4,5 at Δ=2^a3^b q^c r^d with all three odd exponents in {4,5}, arbitrary 5≤q<r, and also the ordinary nonreal case at a=6. Its hereditary statement covers all four input exponents at most five.
3. unbounded.tex removes the former cap of 25 in fam:hereditary. It proves WGT for all 2^a p² q^b t^c m with a≤5, p,q,t distinct odd primes and b,c arbitrary.
4. more-squares.tex supplies a square with cubes test at four and five primes, the odd-dimension restrictions on the profile index, and the odd eleven-square family. For example 11² 3^b q^c t^d is excluded as a minimal obstruction for b≤9, with c,d unrestricted.
5. dual57.tex proves fam:dual and its hereditary corollary. The table exclusion covers every 2^a 3^b 5² 7² and the same times 11³, a,b≥2. The WGT statement covers every 2^a 3^b 5² 7² m with unrestricted nonnegative a,b.
6. multisquare.tex and manyrules.py supply a chart of 155 further families, each varying the last prime or its exponent without a dimension bound. For ordinary and positive targets at the strict 216000² cutoff, using fam:dual then fam:multisquare in place of the residual red:no4sq rule gives 86 and 2831 exclusions respectively across the two table types. These are decisions on possible minimal obstructions. The global square-full divisibility test must still cover every possible minimal divisor for a WGT conclusion on an input dimension.

Here m in hereditary statements is square-free and coprime to all the displayed primes. The former frontier and subsequent endpoints use the separate continuation articles. The parameter ranges in this folder certify unions of families. A positive entry remaining in a chart or the end of a verified range does not assert existence.

## Reproduction

Run Python 3.10 or later without optimization. Compare stdout to the same-stem logs. Use a C++17 compiler.

    python3 -B dyadic_caps.py
    python3 -B verify_odd.py
    python3 -B replacements.py
    g++ -std=c++17 -O3 all_dyadic.cpp -o all_dyadic
    ./all_dyadic
    python3 -B unbounded.py
    python3 -B odd-profile.py
    python3 -B dual57.py
    python3 -B verify_multi.py

The imports used here include odd_square.py, projection.py, multiproject.py and manyrules.py. The original seven-base dyadic calculation is verification/dimension/check_dyadic.cpp in the archive. The optional integration check coverage_many.py takes the path to a current216-format ledger.tsv.gz. In manyrules.py, classify(E,pos) expects valuations of M, including its full dyadic exponent. It subtracts one at two for a positive obstruction, and returns None outside the assigned chart and dual-square exclusions.
