"""Run the independent calculations with the same Python interpreter."""
from pathlib import Path
import subprocess,sys
if not __debug__:
    raise RuntimeError("Enable assertions for the checks.")
for test in sorted(Path(__file__).resolve().parent.glob("verify_*.py")):
    print("START", test.name, flush=True)
    subprocess.run([sys.executable, str(test)], cwd=test.parent, check=True)
    print("PASS", test.name, flush=True)
