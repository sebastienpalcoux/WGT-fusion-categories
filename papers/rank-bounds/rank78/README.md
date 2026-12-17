# Rank at least 78 for non-pointed simple integral modular categories

[Read the manuscript](Rank-78.pdf) or [open its LaTeX source](Rank-78.tex). The [proof guide](Proof-guide.md) maps each direct exclusion to its page and source line.

Theorem A gives a lower bound of **78** for the rank of a non-pointed simple integral modular category. If the global dimension is nonsquare, the bound is **79**. For an odd square the bound is **177**. The open case at rank 78 has even square dimension.

These are research-draft conclusions. Section 212 on page 563 and the [open-case note](OPEN-CASES.md) distinguish the completed calculations from the interrupted search. The numerical labels in the filenames refer to successive target bounds. In particular files ending in 79 do not assert a universal rank bound of 79.

The calculations for square-free parts two, three, and at least five are given in Propositions 10.10, 11.7 and 12.2. The additional scripts and their recorded outputs are in [verification/frontier/rank](verification/frontier/rank). They are independent of the unfinished square search. The [verification through rank 77](verification/rank) and its [audit](verification/audit) retain their original numbering.

To read the paper, open the included PDF. To typeset it from source, run `pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error Rank-78.tex` three times in this folder, using a full TeX Live installation. For integrity verification run `sha256sum --quiet -c SHA256SUMS.txt`. The long arithmetic replays are optional.

## Completed square calculation through rank 77

The first estimates leave 1,003 prime sets and 6,264 combinations of prime set and maximal mixed supports. Local restrictions reduce these to 68 prime sets. A preliminary profile describes the prime support of the square root of the global dimension, the mixed supports, the number of denominators equal to four, the packet indices, and restrictions on exponents and sparse digits. Two profiles may overlap, and exponents may have no upper bound.

| Prime factors | Preliminary profiles | Direct exclusions | Parents sent to recursion | Distinct jobs | Open |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 8 | 0 | 8 | 8 | 0 |
| 4 | 774 | 286 | 488 | 494 | 0 |
| 5 | 1,781 | 796 | 985 | 1,031 | 0 |
| 6 | 973 | 288 | 685 | 707 | 0 |
| 7 | 37 | 12 | 25 | 25 | 0 |
| 8 | 0 | 0 | 0 | 0 | 0 |
| **Total** | **3,573** | **1,382** | **2,191** | **2,265** | **0** |

The 51 direct results include the exclusion of all 59 preliminary profiles with eight fours. Only two prime sets have every preliminary profile excluded directly. They are {2,3,13,19} with ten profiles and {2,7,11,19} with one. All other sets require at least one denominator calculation.

Further restrictions change 118 profiles. The resulting 2,320 assignments include 55 repeats. The recursion visited 565,061,184 nodes and carried forward 5,657,403 intermediate intervals. Every interval closed. At each cutoff, larger denominators enter an upper weight estimate or continue to the next stage. The calculation imposes no fixed maximum dimension.

## Consequences independent of the rank bound

Let $M^2$ be the global dimension and let a label of degree $d$ have denominator $M/d$. A prime is a packet prime if it occurs as a denominator. The following results apply without an upper bound on rank.

* For a packet of prime $p$ and index $j$, write $h$ for the number of proper inertia orbits. If the degrees in such an orbit sum to $D$, then $D^h>j p^{h-2}M$. This strengthens the earlier index-one moment estimate.
* At every odd prime $p$, take a principal character of defect $\delta=v_p(D/d^2)\ge2$ in global dimension $D$. Both the $p$-part of the conductor of its character field and the order of its local phase divide $p^{\delta-1}$. This saves a factor of $p$ in the usual codegree bound. The argument also covers nonsquare dimension. In particular all principal characters of defect two are tame. If $v_3(D)=2a\ge6$, all principal ternary heights are at most $a-2$.
* Every even global dimension is divisible by 16. At dyadic valuation five, all even-degree labels of the principal block are fixed by dyadic inertia and their dyadic phases have order dividing eight.
* For $M=2^\alpha3^\beta\cdot5005$ with $\alpha,\beta>0$, the four primes 5, 7, 11, 13 cannot all have packets of index one.
* For $M=2^\alpha3^\beta\cdot5pq$ with $\alpha,\beta\ge2$, simultaneous packets at 5 and $p$ of index one and at $q$ of index $j$ are impossible for $(p,q,j)$ equal to $(7,11,2)$, $(11,13,2)$, $(11,19,1)$ or $(13,17,1)$.
* With six denominators equal to four and prime support {2,3,5,7,$q$}, where $q=17,19,23$, a seven-packet of index one or two and a $q$-packet of index one cannot coexist. Activity at five is unrestricted. For $q=11,13$, packets at five and $q$ cannot coexist, regardless of activity at seven.
* With six denominators equal to four and prime support {2,3,5,13}, a packet of index one at thirteen is impossible.

## Two last quartets

In the six-fours argument with packets at five and $q=11$ or $13$, two signed quartets at five survive the degree, gcd and sum tests. Their weighted terms are $(44,594,-1176,539)$ at $M=582120$ and $(224,624,-756,-91)$ at $M=2358720$. In each case, just three arrays give the required first character moment. The [second moments](verification/audit/quartets78.out) never equal the required 1,936 and 8,281, respectively. The [exact checker](verification/rank/fusion57q.py) and the proof labeled `sq:fusion57q` give the details.

## Files for review

* [Review notes](verification/audit/review.md) describe the independent checks and the assumptions they test.
* The [prime sets](verification/audit/prime_sets.tsv), [counts by number of fours](verification/audit/families.tsv), [preliminary profiles](verification/audit/profiles.tsv), [recursive assignments](verification/audit/recursive.tsv) and [C++ inputs](verification/audit/jobs.txt) include every case. Indices start at zero.
* The [main transcript](verification/rank/replay.txt) gives all the direct exclusions and the stage totals. The ordinary and sanitized runs produced identical text.
* The [calculation through rank 76](verification/through76), [calculation through rank 75](verification/through76/through75) and [calculation through rank 74](verification/through76/through75/through74) preserve the earlier audit scripts and their numbering. The manuscript includes the corresponding proofs.

## Replay records

The main runs took 30 min 55.830 s with ordinary arithmetic and 46 min 24.308 s with the sanitizer on a shared Linux host. They produced the same [transcript](verification/rank/replay.txt), with SHA-256 digest `54c065af7716f6d56b424c1fb6e284e4c5b3915122ee1d38ffaa610d43f653c7`. The [source manifest](verification/audit/cert78final.sha256) identifies the inputs for the even-square calculation.

## Reproduction

Use Python 3.10 or later, with assertions enabled, and `g++` with C++17, signed 128-bit integers, GMP development headers and C++ bindings, and the undefined-behavior sanitizer. The reported runs used Python 3.12.14, g++ 14.2.0 and GMP 6.3.0 on Linux. The Python programs use the standard library. Compilation and execution must be allowed in the temporary directory. Run from this directory.

```sh
set -eu
unset PYTHONOPTIMIZE
export PYTHONHASHSEED=0
work=$(mktemp -d)
export TMPDIR="$work"
sha256sum --quiet -c SHA256SUMS.txt
python3 -B verification/audit/extra_checks78.py
python3 -Bu verification/rank/census.py > "$work/census.txt"
cmp "$work/census.txt" verification/rank/replay.txt
python3 -Bu verification/rank/ubsan.py > "$work/ubsan.txt"
cmp "$work/ubsan.txt" verification/rank/replay.txt
```

The first Python command repeats the supplemental calculations, including both inherited cases. The two main commands compile fresh executables and recompute the entire even square census. Omit `--checkpoint` during verification. It exists only to resume a trusted local calculation. A successful `cmp` is silent. Both outputs should end with `No square dimension at rank <= 77.`

The delivered `odd.py` removes an unused wildcard import of the absent module `sieveE`. The two inherited Python counter tables were checked against the sorted pairs printed by this script. Its transcript uses that format. The earlier nonsquare script and transcript cover the preceding bound. The additional rank-78 checks are archived separately.


For a separate check of the arithmetic and saved prefixes, run the following from the same directory with the same environment. This computation uses GMP at every stage on a 51-job sample and compares each native-compatible stage with the signed 128-bit implementation. The cutoffs differ from the main computation.

```sh
python3 -B verification/audit/wide78.py > "$work/alternate.txt"
cmp "$work/alternate.txt" verification/audit/wide78.out
```
