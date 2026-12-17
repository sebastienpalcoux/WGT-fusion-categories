#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONHASHSEED=0
python3 -Bu negative/check.py
python3 -Bu scalar.py
