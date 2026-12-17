"""Check the profile and cutoff bookkeeping of an extra GMP run.

Use one positional argument for the TSV written by replay_gmp.py.
Append --eight for the eight-profile version.
"""
from collections import Counter,defaultdict
import csv
from pathlib import Path
import sys
assert __debug__ and (len(sys.argv)==2 or sys.argv[2:]==['--eight'])
eight='--eight' in sys.argv[2:]
audit=Path(__file__).resolve().parent
with (audit/'profiles.tsv').open() as stream:
    sizes={int(row['id']):int(row['k']) for row in csv.DictReader(stream,delimiter='\t')
           if row['exclusion']=='recursion'}
assert len(sizes)==1879
special={512,530,540,541,549,564,728,730}
if eight: sizes={i:sizes[i] for i in special}
done=set()
counts=defaultdict(Counter)
partial={}
with Path(sys.argv[1]).open() as stream:
    for row in csv.DictReader(stream,delimiter='\t'):
        i,cut,n,prefixes=(int(row[tag]) for tag in ('profile','cutoff','nodes','prefixes'))
        assert i in sizes and i not in done
        large=sizes[i]>=6
        schedule=(350,7000,55000,410000,4200000,41000000,300000000) if large else (3400,70000,410000,4200000,41000000,300000000)
        j=partial.get(i,0)
        assert n>=0 and prefixes>=0 and schedule[j]==cut
        for name in (['All','Large' if large else 'Small']+(['Eight difficult'] if i in special else [])):
            counts[name].update(nodes=n,intervals=prefixes,profiles=int(not prefixes))
        if not prefixes:
            done.add(i)
            partial.pop(i,None)
        else:
            partial[i]=j+1
assert not partial and done==set(sizes)
for name in (('Eight difficult',) if eight else ('Large','Small','Eight difficult','All')):
    x=counts[name]
    print(name,'profiles',x['profiles'],'nodes',x['nodes'],'intermediate intervals',x['intervals'])
print('All selected denominator recursions reached zero open intervals.')
