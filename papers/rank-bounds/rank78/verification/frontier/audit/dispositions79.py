"""Publish final assignments while preserving all original job IDs.

Run against a folder containing coverage79.py's initial tables. No
calculation is omitted unless the exact additional theorem applies.
"""
from pathlib import Path
from collections import Counter
from ast import literal_eval
import sys,csv
assert __debug__ and len(sys.argv)==2
base=Path(sys.argv[1])
extra={3066:1879,3067:1880,3272:2003,3273:2004}
def load(name):
    with (base/(name+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(name,rows):
    with (base/(name+'.tsv')).open('w') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
profiles=load('profiles')
assignments=load('recursive')
assert len(profiles)==4196 and len(assignments)==2965
for i,j in extra.items():
    row=profiles[i]
    assert row['id']==str(i) and row['S']=='2,3,5,7,11,13' and row['m']=='6'
    assert row['j']=='0,0,1,2,0,1' and row['edge_products'] in ('-','6') and row['dense_product']=='1'
    assert row['exclusion']=='recursion'
    row['exclusion']='sq:h7q78'
    a,=[r for r in assignments if int(r['job'])==j or int(r['preliminary'])==i]
    assert int(a['preliminary'])==i and int(a['job'])==j and a['children']=='1' and a['refined']=='0'
remaining=[r for r in assignments if int(r['preliminary']) not in extra]
ids={int(r['job']) for r in remaining}
assert ids==set(range(2665))-set(extra.values())
assert {int(r['preliminary']) for r in remaining}=={int(p['id']) for p in profiles if p['exclusion']=='recursion'}
assert len(remaining)==2961
write('final_profiles',profiles)
write('final_assignments',remaining)
counts=Counter(p['exclusion'] for p in profiles)
assert len(counts)==57 and counts['recursion']==2476 and counts['sq:h7q78']==50
lines=(base/'jobs.txt').read_text().splitlines(keepends=True)
assert len(lines)==2665
with (base/'final_jobs.txt').open('w') as f:
    for k,line in enumerate(lines):
        i,x=line.split(' ',1)
        assert int(i)==k and literal_eval(x)[0]==78
        if k in ids:f.write(line)
print('Final direct count',len(profiles)-counts['recursion'],'including',counts['sq:h7q78'],'by sq:h7q78')
print('Remaining parents',counts['recursion'],'assignments',len(remaining),'distinct jobs',len(ids))
