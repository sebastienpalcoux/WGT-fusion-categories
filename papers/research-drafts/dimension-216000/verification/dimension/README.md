# Checking the dimension manuscript

Dimension.tex explains how each calculation enters the proof. Reproduction checks the finite assertions and transcript agreement. The mathematical reductions need a separate review.

## Reproduction

From this directory use Python 3 with assertions enabled, a C++20 compiler and writable temporary space. The recorded runs used Python 3.14.4 and GCC 15.2.0 on 64-bit Linux. The Python programs use the standard library. The C++ code uses GNU extensions. CXX defaults to g++. The driver runs serially in temporary directories.

    python3 verify.py
    python3 verify.py --part ordinary-all --part positive6
    python3 verify.py --sanitize
    python3 ../inline.py

The second command illustrates how to select individual parts. The third enables undefined-behavior sanitization for C++. The last runs short Python calculations from the manuscript, including two variants of listing 10. It checks the digest of Dimension.tex before executing any of its trusted source. Listing 4 contains command lines and listing 11 is inserted into listing 10.

## Coverage

* The profiles and shortlist checks concern the dimension candidates. The dyadic, six, quintic, seventy-two, paired and ternary checks implement local restrictions in the paper.
* The degree18 test treats the positive quotients with dyadic valuation eight and ternary valuation six or seven, replacing three earlier calculations with one. The positive9 check treats dyadic valuation nine. The positive6 directory treats the four-prime positive case at quotient dimension 88200 squared.
* The checks ending in twenty and the ordinary-all, ordinary-seventy, ordinary-contacts, ordinary-low, eighty, twocolor, neutral80, ordinary-forty, ordinary-shadow and ordinary-eighteen tests are used in the exclusion of ordinary dimension 108000 squared. The ordinary-all check is much longer than the other tests.
* The d72 and orbit40 checks concern the slightly degenerate case at six times 54000 squared. The ot5 check treats ordinary dimension three times 88200 squared.
* The inertia13 test treats the positive case for three primes with largest prime thirteen and dyadic valuation eight in the positive table.
* Use a POSIX shell for the ot5 and p7 subdirectories. The p7 check concerns the positive quotient at twice 88200 squared and the corresponding ordinary case with nonreal central charge. The driver copies each directory into temporary space before running its shell file. Combine standard error and standard output if comparing that component by hand.

The directory expected contains one reference file per part. A full serial run produces the lines of ../dimension.txt. Diagnostic progress on standard error from the other programs is separate from the comparisons. See ../printed.txt for the calculations printed in the manuscript.

The four checks beginning with positive-forced treat the positive quotient of dimension 108000 squared. The proof using the fourth moment in the fusion ring needs no external search.
    
The six test allows exponents up to four on both odd parts of the degrees. The seven test is a variation on degree18 at quotient dimension 148176 squared. It stops with eight assignments. The proof in the manuscript excludes their four norm patterns by hand.

Three further checks treat the ordinary case at twelve times 54000 squared, under the hypotheses stated in the manuscript. The transfer calculation tests mixed dyadic heights at a critical label. It constructs the input internally. The last four columns of the detailed output give the input number, the number of eligible columns, the number of search nodes and the number of completions. It repeats the mixed-height check for the uniform projection in a later subsection of Section 38. The two twelve scripts treat the homogeneous case. The orbit matrix comparison for type IV is included in twelve-hom.

    python3 verify.py --part transfer --part twelve-hom --part twelve-type-I

The twelve-targets test reproduces the ten rows of the local calculation for a three-free degree 80 with a nonconstant list of residues at the twelfth multiple. It also verifies the constraints on the selected orbit matrices. The first three input counts are 222572, 5939 and 363. The test regenerates them from the files in transfer and the list generator in twelve-hom.py.

    python3 verify.py --part twelve-targets

The twelve-coverage test starts from the same 363 full-rank systems as twelve-hom. It calculates the four columns of the table in the uniform case and checks the claims on neutral and active residues in all surviving systems.

    python3 verify.py --part twelve-coverage

The twelve-shape-four program checks the matrices and both aggregate bounds on phases of order four. It runs in Python using exact integers.

    python3 verify.py --part twelve-shape-four

The twelve-shape-three-local check separates the two marked subsets on each of the 363 ternary lists. The common48 folder covers the ordinary four-prime problem at dimension 176400 squared through the common-label theorem. The negative48 test checks the signed degree equalities for the four-singleton and five-neutral shapes at three. These three new checks use ordinary Python integers.

    python3 verify.py --part twelve-shape-three-local --part common48 --part negative48

The twelve-phase test verifies two linear systems for the 104 remaining profiles when the scalar has square minus one modulo five at twelve times 54000 squared.

    python3 verify.py --part twelve-phase

The twelve-negative test checks the parity of the neutral entries in the remaining lists of the homogeneous ternary calculation. The twelve-combine72 test checks the two degree equations and incompatible divisibilities for the simultaneous occurrence of degrees 72 and 288. The tests degree144 and degree36 concern the ordinary four-prime dimension 176400 squared. The first includes the initial common-position calculation and the exclusion of degree 144. The second uses that result to exclude degree 36 and mixed dyadic blocks at degree 72. Both need g++ and create their intermediate files inside temporary directories. The degree144 test includes several long matrix enumerations.

    python3 verify.py --part twelve-negative --part twelve-combine72 --part degree36 --part degree144

The line48 test concerns the negative ternary congruence at a common degree 48. It uses active.py and defect.py under degree144 to compare two sets of blocks. It then checks the possible degree multisets on the neutral positions of the principal dyadic block. All arithmetic is exact.

    python3 verify.py --part line48

Additional checks on the neutral positions at three use twelve-neutral-six.py with twelve-hom.py in the three-prime problem, and neutral48.py in the four-prime problem. The second check lists the residues of the ternary action with multiplicities on individual inertia orbits.

    python3 verify.py --part twelve-neutral-six --part neutral48

The first homogeneous shape for a common degree 72 uses the files in degree72. The calculation takes the dyadic matrices from the degree 144 test and changes the divisibility conditions and the two rank tests. Then it tests contacts in both directions and verifies the bounds on two scalars.

    python3 verify.py --part degree72 --sanitize

At a common degree 48 the case of zero displacement at three is tested in two steps. The first step reuses the neutral list generator in degree144/scalars.py. The second step uses neutral48.py with and without the restriction to parameters prime to seven. The earlier rank-sixteen and contact tests are unchanged.

    python3 verify.py --part columns48 --part tern48

For the positive displacement at a common degree 48 the test positive48.py uses the homogeneous forms of neutral48.py. No other data files are needed.

    python3 verify.py --part positive48

For the nonuniform case at 12 times the square of 54000, the two tests use the file twelve-hom.py supplied with this draft.

    python3 verify.py --part twelve-graph --part twelve-nine

The minimum-valuation and fourth-shape computations for a common degree 72 are in fourth72. Its matrix generator agrees with degree72/negative/matrix.py. Both individual and orbit conditions at three are tested before the two spectral extensions at five and seven.

    python3 verify.py --part fourth72 --sanitize
