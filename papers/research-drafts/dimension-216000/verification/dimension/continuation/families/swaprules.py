"""Checked two-prime exceptions from swap.py. All exponents on p."""
from pathlib import Path
DATA="""\
193 28 0 0
181 28 1 0
157 28 0 0
151 28 1 1 17
131 28 0 0
127 28 0 0
113 28 1 1 53
109 28 1 1 53
101 28 3 3 41 71 73
97 28 3 2 13 17
89 28 2 1 11
79 28 1 1 29
73 28 6 6 17 19 29 53 89 97
71 28 3 3 31 37 151
67 28 3 3 23 29 37
61 28 14 14 13 17 19 23 29 37 41 43 53 73 101 109 113 157
53 28 11 11 13 17 19 23 29 37 43 73 89 101 193
43 28 7 7 11 13 17 19 23 29 89
41 28 18 18 5 7 11 13 17 19 23 29 31 37 53 61 71 73 79 97 113 131
37 28 11 11 5 7 11 13 17 23 29 31 53 97 193
"""
remaining={}
for line in DATA.splitlines():
    p,n,b,e,*r=map(int,line.split())
    assert p not in remaining and n==28 and 0<=e<=b<=n and e==len(r) and sorted(set(r))==r
    remaining[p]=frozenset(r)
def impossible(p,r):
    # Caller checks 2^a 3^b r^c p^j with a<=9, b,c<=4, p!=r and r>3.
    return p in remaining and r not in remaining[p]

if __name__=="__main__":
    import sys
    assert DATA==Path(sys.argv[1]).read_text()
