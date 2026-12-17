# Three-prime family calculations

The paper gives these proofs in Section 43. The aggregate driver in the parent directory runs them with temporary build space.

```sh
python3 -B ../replay.py --part three
```

The threshold computation and family6 use the earlier local matrices, with unrestricted ranges of the remaining exponents. The original C++ and Python files needed for family6 are two directories above. The quintic and seven programs verify the restrictions on support and exponents. The boxes calculation lists all maximal simultaneous caps available from the specified tests, together with the complete list of three-prime candidate shapes of minimum exponent at least five below the current strict cutoff. It writes boxes.csv to the working directory. The aggregate replay compares both that file and the summary on standard output.
