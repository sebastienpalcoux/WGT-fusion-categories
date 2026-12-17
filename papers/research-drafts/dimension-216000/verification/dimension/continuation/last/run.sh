#!/bin/sh
# Self-contained. No path to earlier verification programs required.
set -eu
here=$(CDPATH= cd "$(dirname "$0")" && pwd)
export PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
exec python3 "$here/replay.py"
