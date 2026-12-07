#!/usr/bin/env python3
"""Validate the preserved Lean sources and, by default, run their original kernel-check driver."""
import argparse
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'checks'))
from common import (ERRORS, emit, file_digest, lean_environment, prepare_project,
                    report_error, require, run_logged, safe_report_path, verify_package,
                    write_files)


def inspect_sources(state):
    """Reuse the preserved dependency driver without invoking Lean or Lake."""
    with TemporaryDirectory(prefix='rank45-sources-') as temporary:
        project = write_files(state['project'], Path(temporary) / 'project')
        driver = project / 'scripts/recheck_direct.py'
        spec = importlib.util.spec_from_file_location('rank45_preserved_driver', driver)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        modules = module.local_modules()
        closure = module.ordered_closure(modules)
        source_hashes = {name: file_digest(modules[name]) for name in closure}
        record = json.loads(state['original']['current_verification/recheck_direct_report.json'])
        require(record['status'] == 'passed' and record['targets'] == list(module.TARGETS),
                'The retained kernel record does not cover the current targets.')
        require(source_hashes == record['source_sha256'],
                'The public import closure differs from its retained successful validation.')
        for audit in record['audits']:
            require(audit['exit_code'] == 0 and
                    file_digest(project / 'theory' / audit['file']) == audit['sha256'],
                    'A dependency-audit source differs from its retained successful record.')
        lean_files = sorted(project.rglob('*.lean'))
        forbidden = []
        for path in lean_files:
            text = module.without_comments(path.read_text(encoding='utf-8'))
            for match in re.finditer(r'\b(?:sorry|admit|axiom)\b', text):
                forbidden.append({'file': path.relative_to(project).as_posix(),
                                  'token': match.group(0)})
        require(not forbidden, 'A Lean source contains a forbidden proof placeholder/declaration.')
        generator = project / 'scripts/make_elementary_cases.py'
        checked = subprocess.run([sys.executable, '-B', str(generator), '--check'],
                                 cwd=project, text=True, capture_output=True)
        require(checked.returncode == 0, 'The elementary-case generator does not reproduce the preserved file.')
        all_hashes = {p.relative_to(project).as_posix(): file_digest(p) for p in lean_files}
        return {
            'status': 'passed', 'lean_files': len(lean_files),
            'local_library_modules': len(modules), 'public_import_closure_modules': len(closure),
            'public_and_compatibility_targets': list(module.TARGETS),
            'missing_or_cyclic_local_imports': [],
            'all_lean_source_hashes_sha256': sha256(json.dumps(all_hashes, sort_keys=True).encode()).hexdigest(),
            'retained_kernel_record_sha256': sha256(state['original']['current_verification/recheck_direct_report.json']).hexdigest(),
            'current_closure_matches_retained_record': True,
            'dependency_audit_sources_bound': len(record['audits']),
            'forbidden_tokens_outside_comments_and_strings': forbidden,
            'lexical_scan_caveat': 'This source scan is not a substitute for kernel validation or proof-term dependency audits.',
            'elementary_generator': {'exit_code': checked.returncode, 'stdout': checked.stdout.strip(),
                                     'source_sha256': file_digest(generator)},
            'fresh_kernel_build': False, 'fresh_kernel_check': False,
            'scope': 'Fresh source/import/generator checks and exact binding to the retained successful kernel record; no Lean or Lake command was run.',
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--sources-only', action='store_true', help='Check source identities, imports and generator; no persistent setup or Lean execution')
    mode.add_argument('--prepare', action='store_true', help='Restore lean/work/project for manual toolchain/cache setup; do not run Lean')
    parser.add_argument('--report', type=Path, help='Write a fresh result outside the immutable payload')
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1], help=argparse.SUPPRESS)
    args = parser.parse_args()
    try:
        state = verify_package(args.root)
        root = state['root']
        if args.report:
            safe_report_path(root, args.report)
        result = {'status': 'passed', 'source_verification': state['report'], 'fresh_kernel_build': False}
        if args.sources_only:
            result.update(mode='sources only', source_analysis=inspect_sources(state),
                          scope='Exact preserved source identities, import closure and generator; no Lean kernel run.')
            emit(result, root, args.report)
            return 0
        project = prepare_project(state)
        result['project_directory'] = str(project)
        if args.prepare:
            result.update(mode='prepare only', scope='Exact project restored for local setup; no Lean kernel run or download.')
            emit(result, root, args.report)
            return 0
        logs = root / 'lean/work/results'
        environment, missing = lean_environment(project)
        if missing:
            result.update(status='not run: local setup required', mode='kernel check', missing=missing,
                          setup='See lean/README.md. Install the pinned Lean 4.19.0 toolchain and prepare the pinned '
                          'mathlib/dependency cache in lean/work/project/theory, then rerun python -B lean/check.py. '
                          'This entry point does not download anything.')
            emit(result, root, args.report or logs / 'current.json')
            return 2
        driver = project / 'scripts/recheck_direct.py'
        run = run_logged([sys.executable, '-B', str(driver), '--log-dir', str(logs)],
                         project / 'theory', logs / 'wrapper.log', environment)
        driver_report = logs / 'recheck_direct_report.json'
        details = json.loads(driver_report.read_text()) if driver_report.is_file() else {}
        result.update(mode='kernel check', status='passed' if run['exit_code'] == 0 else 'failed',
                      driver_sha256=file_digest(driver), execution=run,
                      fresh_kernel_build=bool(details.get('built')),
                      fresh_kernel_check_passed=run['exit_code'] == 0,
                      local_modules_built=len(details.get('built', [])),
                      scope='Executed the unchanged direct-proof driver using the pinned local toolchain. '
                      'The external coverage input H, and P44, Plo, C for the retained stronger interface, are not discharged by this kernel check.',
                      driver_report=str(driver_report))
        emit(result, root, args.report or logs / 'current.json')
        return 0 if run['exit_code'] == 0 else 1
    except ERRORS as error:
        return report_error(error)


if __name__ == '__main__':
    raise SystemExit(main())
