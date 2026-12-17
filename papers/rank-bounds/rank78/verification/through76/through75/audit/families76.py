"""List the overlap of supplemental theorems with the frozen replay."""
import csv,sys
from collections import Counter
from pathlib import Path
assert __debug__ and len(sys.argv)==2
totals=Counter()
membership=Counter()
print('profile','support','packet_indices','original_route','additional_theorems',sep='\t')
with (Path(sys.argv[1])/'profiles.tsv').open() as f:
    for row in csv.DictReader(f,delimiter='\t'):
        if int(row['m'])!=6:
            continue
        s=tuple(map(int,row['S'].split(',')))
        J={p:j for p,j in zip(s,map(int,row['j'].split(','))) if j}
        extra=[]
        if s==(2,3,5,7,13) and set(J)>={7,13}:
            extra.append('sq:fusion713')
        if len(s)==4:
            if len(J)>=2 and sum(s)-2<=69:
                extra.append('sq:twins76')
            if set(J)&{7,11}:
                extra.append('sq:packet71176')
        if extra:
            route=row['exclusion']
            print(row['id'],row['S'],row['j'],route,','.join(extra),sep='\t')
            totals['all']+=1
            totals[route]+=1
            membership.update(extra)
assert totals=={'all':72,'recursion':53,'sq:odd71376':8,'sq:mixedshape76':4,'sq:sevenm676':7}
assert membership=={'sq:fusion713':14,'sq:twins76':15,'sq:packet71176':52}
