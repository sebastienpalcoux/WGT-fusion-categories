#!/usr/bin/env python3
"""Reconstruct the original supplement and run its unchanged bounded checks by default."""
import argparse
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'checks'))
from common import (ERRORS, emit, file_digest, reconstruct_original, report_error,
                    run_logged, safe_report_path, verify_package, write_files)
from scope import check_overlay, install_overlay


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    extra = parser.add_mutually_exclusive_group()
    extra.add_argument('--arithmetic', action='store_true', help='Also run the original source verifier, including its arithmetic/preflight checks')
    extra.add_argument('--partitions', action='store_true', help='Also run the original verifier with --partitions; requires the native compiler')
    extra.add_argument('--full', action='store_true', help='Also run the original verifier with --full; recomputes the census')
    parser.add_argument('--jobs', type=int, default=3, help='Workers for the explicitly requested full census')
    parser.add_argument('--report', type=Path, help='Write a fresh combined result outside the immutable payload')
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1], help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    try:
        state = verify_package(args.root)
        root = state['root']
        if args.report:
            safe_report_path(root, args.report)
        result = {'status': 'passed', 'source_verification': state['report'], 'checks': [],
                  'current_scope_overlay': check_overlay(root),
                  'mode': 'full' if args.full else 'partitions' if args.partitions else 'arithmetic' if args.arithmetic else 'bounded checks',
                  'fresh_kernel_build': False, 'full_census_requested': args.full,
                  'source_preflight_requested': args.arithmetic or args.partitions or args.full,
                  'scope': 'The default checks frozen witnesses, selected prefix examples and recovered source provenance. '
                           'It runs neither native preprocessing nor a full census. Optional flags invoke the actual '
                           'original source verifier; mathematical necessity and the external execution boundary remain distinct.'}
        with TemporaryDirectory(prefix='rank45-check-') as temporary:
            work = Path(temporary)
            original = reconstruct_original(state, work / 'original')
            elementary = work / 'elementary.json'
            recovery = work / 'recovery.json'
            commands = [
                ('elementary witnesses', original / 'check_elementary_certificates.py', ['--report', str(elementary)], elementary),
                ('prefix examples', original / 'audit_search_prefix.py', ['--examples'], None),
                ('recovered source provenance', original / 'coverage_recovery_verification/verify_recovered_sources.py',
                 ['--report', str(recovery)], recovery),
            ]
            for index, (name, script, options, report) in enumerate(commands):
                run = run_logged([sys.executable, '-B', str(script), *options], original, work / (str(index) + '.log'))
                entry = {'name': name, 'source_sha256': file_digest(script), **run}
                if report and report.is_file():
                    entry['result'] = json.loads(report.read_text())
                elif name == 'prefix examples' and run['exit_code'] == 0:
                    entry['result'] = json.loads((work / (str(index) + '.log')).read_text())
                result['checks'].append(entry)
                if run['exit_code']:
                    result['status'] = 'failed'
                    emit(result, root, args.report)
                    return 1
            if args.arithmetic or args.partitions or args.full:
                source = write_files(state['source'], work / 'source')
                install_overlay(source)
                script = source / 'verify.py'
                options = ['--full', '--jobs', str(args.jobs)] if args.full else ['--partitions'] if args.partitions else []
                run = run_logged([sys.executable, '-B', str(script), *options], source, work / 'source-verifier.log')
                result['checks'].append({'name': 'original source verifier', 'source_sha256': file_digest(script),
                                         'arguments': options, **run})
                result['status'] = 'passed' if run['exit_code'] == 0 else 'failed'
        result['full_census_completed'] = args.full and result['status'] == 'passed'
        emit(result, root, args.report)
        return 0 if result['status'] == 'passed' else 1
    except ERRORS as error:
        return report_error(error)


if __name__ == '__main__':
    raise SystemExit(main())
