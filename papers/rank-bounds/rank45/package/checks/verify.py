#!/usr/bin/env python3
"""Verify the complete portable package, source identities and shared proof bindings."""
import argparse
from pathlib import Path
import sys
sys.dont_write_bytecode = True
from common import ERRORS, emit, report_error, verify_package


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report', type=Path, help='Write a fresh result outside the immutable payload')
    parser.add_argument('--preflight', action='store_true', help='Check only the four containers; not a complete-package verification')
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1], help=argparse.SUPPRESS)
    args = parser.parse_args()
    try:
        state = verify_package(args.root, preflight=args.preflight)
        emit(state['report'], state['root'], args.report)
        return 0
    except ERRORS as error:
        return report_error(error)


if __name__ == '__main__':
    raise SystemExit(main())
