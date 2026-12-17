# Guide to the rank proof

The [paper](Rank-78.pdf) includes the full arguments at successive rank bounds. The number and page refer to this PDF. The line is the position of the label in the [LaTeX source](Rank-78.tex). The [complete index](verification/audit/labels.tsv) includes numbered equations, sections and all other labeled statements.

The profile counts in this guide and the direct_profiles column of labels.tsv describe the completed square calculation through rank 77. The [open-case note](OPEN-CASES.md) gives the independent counts for actual rank 78.

## Main results

| Result | PDF page | TeX line | Label | Topic |
| --- | ---: | ---: | --- | --- |
| A | 1 | 90 | `rank:main` | Main theorem |
| 10.10 | 48 | 3734 | `n79:two` | Nonsquare dimension, square-free part two through rank 78 |
| 11.7 | 65 | 5232 | `qthree79:end` | Nonsquare dimension, square-free part three through rank 78 |
| 12.2 | 70 | 5688 | `n79:large` | Nonsquare dimension, square-free part at least five through rank 78 |
| 10.6 | 40 | 3064 | `rank:two3` | Nonsquare dimension, square-free part two and three prime factors |
| 10.7 | 41 | 3145 | `two:conclusion` | Square-free part two, remaining supports |
| 11.5 | 56 | 4448 | `rank:three` | Square-free part three |
| 12.1 | 67 | 5445 | `rank:largeq` | Square-free part at least five |
| 15.5 | 87 | 7097 | `odd:result` | Odd square dimension |
| 138.1 | 326 | 29511 | `sq:conclusion` | Square calculation through rank 74 |
| 159.1 | 391 | 35556 | `sq:conclusion76` | Square calculation through rank 75 |
| 154.1 | 378 | 34383 | `sq:fusion713` | Six fours with packets at seven and thirteen on support {2,3,5,7,13} |
| 154.2 | 380 | 34510 | `sq:twins76` | Two packet primes, four primes in all and six fours |
| 154.4 | 382 | 34721 | `sq:packet71176` | No packet below thirteen with four prime factors and six fours |
| 160.3 | 397 | 36049 | `sq:joined77none` | No simultaneous seven and eleven packets on support {2,3,7,11} |
| 160.4 | 398 | 36123 | `sq:qmom77` | Three packets on support {2,3,5,7,q} for q equal to 13, 17 or 19 |
| 161.1 | 404 | 36681 | `sq:eights77` | Exclusion of eight fours at ranks through 76 |
| 160.2 | 396 | 36006 | `sq:proper-powers` | Strict power bound at a packet of index one |
| 175.2 | 447 | 40632 | `sq:signedgap77` | A denominator bound from a signed three-term sum |
| 176.1 | 448 | 40708 | `sq:conclusion77` | Square calculation through rank 76 |
| 177.1 | 452 | 41044 | `sq:proper-strong78` | Power bound at every packet index |
| 177.2 | 452 | 41104 | `sq:highinactive78` | A strict estimate at defect two in the principal block |
| 177.3 | 453 | 41183 | `sq:wild78` | Conductor and phase bounds for every odd principal block |
| 177.4 | 455 | 41323 | `sq:ternaryheight78` | Principal ternary heights in even valuation at least six |
| 177.5 | 455 | 41337 | `sq:twoorbit78` | Dyadic orbit bound and equality case |
| 177.6 | 456 | 41437 | `sq:notthree78` | Divisibility by sixteen in even dimension |
| 177.7 | 456 | 41471 | `sq:twofive78` | Dyadic valuation five and even degrees |
| 177.9 | 457 | 41526 | `sq:powers78` | Simultaneous lower bounds on two exponents |
| 178.1 | 459 | 41693 | `sq:eights78` | Exclusion of eight fours at ranks through 77 |
| 179.1 | 461 | 41875 | `sq:four78` | Four packets of index one on support {2,3,5,7,11,13} |
| 179.2 | 461 | 41935 | `sq:eleven78` | Index two at eleven with packets at five and seven |
| 179.4 | 463 | 42072 | `sq:threeq78` | Three more families of simultaneous packets |
| 189.2 | 483 | 44049 | `sq:extra4gram78` | Concurrent counts at four fours |
| 190.1 | 487 | 44454 | `sq:packet1378` | Six fours with a packet at thirteen on support {2,3,5,13} |
| 191.1 | 489 | 44625 | `sq:fusion717` | Six fours with packets at seven and seventeen |
| 191.2 | 490 | 44716 | `sq:fusion71923` | Six fours with packets at seven and nineteen or twenty-three |
| 191.3 | 491 | 44796 | `sq:fusion57q` | Six fours with packets at five and eleven or thirteen |
| 193.5 | 500 | 45666 | `sq:sixpairs78` | Six fours with two sparse primes |
| 194 | 502 | 45853 | `sq:census78` | Completed enumeration through rank 77 |
| 195 | 506 | 46181 | `rank:partial-start` | Additional restrictions at rank 78 |
| 206.8 | 537 | 49125 | `sq:dual79` | The five digit pairs on four primes |
| 211 | 559 | 51227 | `sq:census79` | Partial reduction in even square dimension at rank 78 |
| 212 | 563 | 51520 | `rank:open` | Open case and limits of the evidence |
| 194.1 | 502 | 45854 | `sq:conclusion78` | Square calculation through rank 77 |

## Direct exclusions at rank 77

Each of the 1,382 direct exclusions is counted under the first applicable result in the driver. The values of $k$ count prime factors of the root of the dimension and $m$ counts denominators equal to four. The table gives the values actually encountered. The result may hold more generally or use additional bounds from the surrounding text. To check an individual case, filter the [preliminary list](verification/audit/profiles.tsv) by label.

| Result | PDF page | TeX line | Label | $k$ | $m$ | Profiles |
| --- | ---: | ---: | --- | --- | --- | ---: |
| 140.1 | 344 | 31206 | `sq:three5` | 4, 5, 6, 7 | 3 | 332 |
| 166.2 | 425 | 38623 | `sq:mixtriple77` | 5, 6 | 0, 1, 2, 3, 4 | 186 |
| 160.7 | 401 | 36392 | `sq:allpacket77` | 5 | 6 | 82 |
| 160.3 | 397 | 36049 | `sq:joined77none` | 4 | 0, 1, 2 | 77 |
| 160.4 | 398 | 36123 | `sq:qmom77` | 5 | 0, 1, 2 | 68 |
| 154.4 | 382 | 34721 | `sq:packet71176` | 4 | 6 | 65 |
| 178.1 | 459 | 41693 | `sq:eights78` | 6, 7 | 8 | 59 |
| 179.4 | 463 | 42072 | `sq:threeq78` | 5 | 1, 2, 3, 4 | 51 |
| 179.3 | 461 | 41956 | `sq:h7q78` | 5, 6 | 0, 1, 2, 3, 4, 6 | 50 |
| 180.3 | 465 | 42299 | `sq:single78` | 5 | 1, 2 | 42 |
| 189.5 | 485 | 44222 | `sq:digit478` | 5, 6 | 4 | 38 |
| 193.2 | 496 | 45224 | `sq:mix6r78` | 5, 6 | 6 | 34 |
| 164.6 | 421 | 38291 | `sq:double71377` | 5, 6 | 0, 1, 2, 4 | 28 |
| 191.2 | 490 | 44716 | `sq:fusion71923` | 5 | 6 | 24 |
| 181.1 | 469 | 42631 | `sq:mixedsmall78` | 4 | 0, 1, 2, 3 | 18 |
| 191.3 | 491 | 44796 | `sq:fusion57q` | 5 | 6 | 18 |
| 154.1 | 378 | 34383 | `sq:fusion713` | 5 | 6 | 16 |
| 154.2 | 380 | 34510 | `sq:twins76` | 4 | 6 | 16 |
| 164.1 | 417 | 37925 | `sq:iso77` | 4 | 4 | 16 |
| 191.1 | 489 | 44625 | `sq:fusion717` | 5 | 6 | 14 |
| 188.1 | 482 | 43915 | `sq:mixthree78` | 5 | 2, 3 | 13 |
| 160.5 | 399 | 36262 | `sq:midmom77` | 5 | 0, 1, 2 | 12 |
| 179.1 | 461 | 41875 | `sq:four78` | 6 | 0, 1, 2 | 12 |
| 180.6 | 467 | 42438 | `sq:smallm78` | 4 | 0, 1, 2 | 12 |
| 179.2 | 461 | 41935 | `sq:eleven78` | 5 | 0, 2 | 8 |
| 185.1 | 478 | 43583 | `sq:mixsparse78` | 5 | 4 | 8 |
| 189.6 | 486 | 44263 | `sq:singleshort478` | 5, 6 | 4 | 8 |
| 130.1 | 310 | 27967 | `sq:five1117` | 5 | 4 | 6 |
| 182.8 | 474 | 43187 | `sq:quad78large` | 4 | 4 | 6 |
| 192.1 | 493 | 44964 | `sq:four6r78` | 4 | 6 | 6 |
| 148.1 | 370 | 33689 | `sq:q23double76` | 6 | 6 | 4 |
| 179.5 | 464 | 42187 | `sq:sign7q78` | 5 | 4 | 4 |
| 182.6 | 472 | 43011 | `sq:quad78mix` | 4 | 4 | 4 |
| 183.2 | 477 | 43464 | `sq:mixdouble78` | 5 | 4 | 4 |
| 184.1 | 477 | 43518 | `sq:mixseven78` | 5 | 4 | 4 |
| 185.2 | 479 | 43653 | `sq:mixmore78` | 5, 6 | 4 | 4 |
| 189.8 | 486 | 44325 | `sq:power478` | 6 | 4 | 4 |
| 190.1 | 487 | 44454 | `sq:packet1378` | 4 | 6 | 4 |
| 191.4 | 493 | 44915 | `sq:mix7s78` | 5 | 6 | 4 |
| 180.1 | 465 | 42257 | `sq:mix51178` | 4 | 3 | 2 |
| 180.2 | 465 | 42280 | `sq:mix72578` | 4 | 2 | 2 |
| 182.3 | 471 | 42859 | `sq:quad78seven` | 4 | 4 | 2 |
| 182.9 | 475 | 43302 | `sq:quad78sparse` | 4 | 4 | 2 |
| 186.1 | 479 | 43685 | `sq:mix71378` | 5 | 4 | 2 |
| 187.1 | 480 | 43731 | `sq:mix71178` | 5 | 4 | 2 |
| 192.2 | 494 | 45031 | `sq:sparsesix78` | 6 | 6 | 2 |
| 193.3 | 499 | 45507 | `sq:mix7111378` | 6 | 6 | 2 |
| 193.5 | 500 | 45666 | `sq:sixpairs78` | 5 | 6 | 2 |
| 180.5 | 466 | 42382 | `sq:jointlow78` | 5 | 3 | 1 |
| 182.1 | 470 | 42743 | `sq:quad78-triple` | 4 | 4 | 1 |
| 182.7 | 474 | 43172 | `sq:quad78pair` | 4 | 4 | 1 |

## Further exponent and digit restrictions

The [refinement list](verification/audit/refinements.tsv) maps the 118 changed preliminary profiles to their new ranges and job numbers. Each row below gives the results used for that family. The extra three sparse-prime cases follow the proposition on a mixed seven. The other 2,073 recursive parents keep their initial ranges.

| Results | PDF pages | Changed profiles | Assignments | Example parent |
| --- | --- | ---: | ---: | ---: |
| 180.6, 180.7 | 467, 468 | 12 | 12 | 16 |
| 182.2 | 470 | 4 | 8 | 44 |
| 192.1 | 493 | 4 | 8 | 129 |
| 192.2 | 494 | 29 | 64 | 1091 |
| 189.5, 189.8, 189.3, 189.4 | 485, 486, 484 | 54 | 133 | 1202 |
| 192.2, 193.3 | 494, 499 | 6 | 12 | 1087 |
| 192.2, 193.5 | 494, 500 | 1 | 2 | 1193 |
| 180.4, 180.5 | 466 | 6 | 6 | 1250 |
| 177.10 | 458 | 2 | 2 | 2733 |

## Denominator calculation

The other 2,191 preliminary profiles give 2,265 distinct jobs. The [assignment table](verification/audit/recursive.tsv) maps each parent to its children and the [C++ input table](verification/audit/switches.tsv) records the conditions used in each job. The [main transcript](verification/rank/replay.txt) gives totals for each cutoff. See the [review notes](verification/audit/review.md) for the supplementary checks and the [replay instructions](README.md) for both full runs.
