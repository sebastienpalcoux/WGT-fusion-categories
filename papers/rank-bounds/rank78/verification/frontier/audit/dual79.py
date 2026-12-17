"""Unrestricted replay of the dual-sparse profile without the optional single-digit cuts."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys,subprocess
assert __debug__
src=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(src))
import census
tag='dual=(r<=74 || (m==4 && r<=78))'
source=(src/'search.cpp').read_text()
assert source.count(tag)==1
source=source.replace(tag,'dual=false')
row=(78,4,4,2,3,5,7,1,6,0,0,0,0,1,2,2,3,3,1,1,1,1,0)
with TemporaryDirectory() as work:
    path=Path(work)
    (path/'search.cpp').write_text(source)
    mode=sys.argv[2]
    flags={'ordinary':['-O3'],'sanitized':['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']}[mode]
    programs={}
    old=0
    pending={}
    for K in (3000,28000,80000,350000,3000000,30000000,300000000):
        wide=K>30000000 or census.needs_wide(row,K)
        if wide not in programs:
            programs[wide]=path/('wide' if wide else 'fast')
            links=['-DWIDE','-lgmpxx','-lgmp'] if wide else []
            subprocess.run(['g++','-std=c++17',*flags,str(path/'search.cpp'),*links,'-o',str(programs[wide])],check=True)
        pending,visits=census.sweep(programs[wide],[(25,row)],K,old,pending)
        print('Unrestricted dual',K,'GMP',int(wide),'visits',visits,'remaining',len(pending.get(25,[])),flush=True)
        old=K
        if not pending:break
    assert not pending
    print('No leaf or open interval on the two-sparse profile.')
