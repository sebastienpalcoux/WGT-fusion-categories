"""Optional integration test against a current216-format ledger."""
from collections import Counter
from manyrules import classify, proof
import gzip
import sys

def coverage(path):
    totals=Counter()
    for line in gzip.open(path,'rt'):
        m,v,old1,old2,a,b,z=line.rstrip().split('\t')
        for pos,rule in enumerate((a,b)):
            if rule not in ('red:no4sq','fam:multisquare','fam:dual'):
                continue
            E={int(s):int(e) for s,e in (part.split('^') for part in v.split())}
            label=classify(E,pos)
            assert label and (rule=='red:no4sq' or rule==label),(E,pos,rule,label)
            totals[label,pos]+=1
    for k,n in sorted(totals.items()):print(*k,n)
    print('Total',sum(totals.values()))

if __name__=='__main__':
    coverage(sys.argv[1])
