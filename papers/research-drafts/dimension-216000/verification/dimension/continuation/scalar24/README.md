# Negative scalars at twenty-four

Run from a terminal with Python 3 and a C++17 compiler named g++.

```sh
sh run.sh ../.. | diff -u expected.txt -
```

Pass ../.. to select the dimension verifier directory. The script
uses the archived degree36/r16.cpp, rank8.py and shapelist.py in a temporary
directory. Its only C++ computation is that original degree-thirty-six
generator at argument 1. The weighted lists in check.py reuse the recursion
from degree72/scalar.py with the bounds in the accompanying proof. All
tests use integer arithmetic. The result requires that any p-neutral
degree twelve in P_p is minimal in its dyadic block, for p equal to five
or seven. The TeX states this dependency explicitly.
