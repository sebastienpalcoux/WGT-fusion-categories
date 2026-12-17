# Third homogeneous shape at degree 72

Run from this folder with Python 3.10 or later and g++ supporting C++17.

```sh
sh run.sh ../.. > transcript.txt 2>&1
diff -u expected.txt transcript.txt
```

The wrapper copies the required sources from degree36, degree144/mixed and fourth72 to a temporary directory. It regenerates the lists and compiles the programs there. Run with assertions enabled. The scripts use only the standard libraries. A single-core replay takes about half a minute on the development machine.

* `third.py` computes the regular cases and local ternary exceptions, generates the low and high matrix lists, and checks the last 384 degree records. It reruns the earlier pair test and singleton test at seven.
* `third.cpp` enumerates the signed subsets, vectors, partitions of the possible exceptions, and eigenvectors over the two prime fields. It emits the surviving rows for the degree check. Every row is selected from scratch.
* `expected.txt` is the combined output of a successful run. The printed matrix, extension, and degree counts count records with multiplicity. The last count, zero, is the number of full signed degree tuples surviving every test.
