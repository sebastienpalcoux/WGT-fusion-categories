"""Run with Python 3.10 or newer with assertions enabled."""
from pathlib import Path
import subprocess,sys
assert __debug__
root=Path(__file__).resolve().parent
for name in ('cycle517','relax517','mixed711check','hits','triples','five_ext','dual11'):
    out=subprocess.check_output([sys.executable,'-B',str(root/(name+'.py'))])
    assert out==(root/(name+'.log')).read_bytes(),name
    print('Verified',name)
