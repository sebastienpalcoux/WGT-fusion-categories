# Checking the simple-group tables in Section 3

Run the following command from this directory with GAP, [CTblLib](https://www.math.rwth-aachen.de/~Thomas.Breuer/ctbllib/) and its required packages installed.

```sh
gap -q -A --quitonbreak groups.g
```

The check passed with GAP 4.14.0, CTblLib 1.3.11, AtlasRep 2.1.9 and GAPDoc 1.6.7. The review used a private GAP package root added with `-l`. A minimal installation can issue load-time warnings for `AllPrimitiveGroups` and `AllTransitiveGroups` when the optional PrimGrp and TransGrp packages are absent. This script calls neither function.

The columns show the number of classes, the sum of the orders of one representative of each nonidentity class, and their total. The script compares the computed values with the printed tables and lists the groups with total at most 77. In the library, `L3(2)` denotes the group also written as `L2(7)`, and `F3+` denotes the simple Fischer group Fi24′. For A7 it also computes the centralizers directly by enumerating permutations and counts their conjugacy classes by Burnside’s lemma. The proof of completeness of the parameter list and the arguments for twisted multipliers are in the manuscript.

The expected final line is

```text
PASS: 64 ordinary tables, 9 survivors, A7 centralizer class counts sum to 74.
```

For reproducibility, the installed CTblLib files matched the [RWTH release archive](https://www.math.rwth-aachen.de/~Thomas.Breuer/ctbllib/ctbllib-1.3.11.tar.gz) byte for byte. Its SHA-256 was `f201e9da571c681a7bbfb1e4683bdb2c80a23b005099ed0453521f59cb443434`. The temporary AtlasRep installation used Debian trixie package `gap-atlasrep_2.1.9-1_all.deb`, verified against the signed Debian package index. All computations use local tables.
