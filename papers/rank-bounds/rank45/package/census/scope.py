#!/usr/bin/env python3
"""Apply the current prose-only scope corrections to extracted census sources.

The historical ZIPs and their receipts stay byte-identical. The public census
wrapper installs this module as scope_correction.py in its temporary extraction.
For a manual extraction, run this file on the extracted producer source folder.
No search predicate, numerical parameter, or task is changed.
"""
import argparse
import ast
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

SOURCE_SHA256 = '5e9d857ee5491e3b988f7d48fb6d7d3953ce60ff9663db143ca553f364e47202'
REFERENCE_SHA256 = '930547c7156974c7b6af6c52025c61bd93de01014f10c766d166a16bd4753ffc'
HISTORICAL_OVERLAY_SHA256 = '1d6358ec2dfba6e69d3a6803a8da2dff3cb3dcc2bcf29bfd1dfc44fbc5de0994'
CORRECTIONS = [
    {
        'path': 'engine_src/nonsquare.py',
        'original_sha256': '91c8ec20285a275ce3e34ebcb5799136cc2113ed4bbae3e079b0e082a1fb5ea3',
        'corrected_sha256': '0dec849f2ce13be8bae88d9a2716c2046e3061ec8ede35d712c42a11a1e1b817',
        'replacements': [
            ['Codegree eight requires rank>=46 by the new theoretical exclusion.',
             'Greatest-degree codegree eight requires rank>=45; this driver uses ranks<=44.'],
        ],
    },
    {
        'path': 'run.py',
        'original_sha256': 'e5c44694a54c8358b6b0041026b31399e607750fa5ababce7ddf385c4a234d13',
        'previous_corrected_sha256': '922b1bbe2e7076c56ac01aeff9bff088b860bdba919ab6ed81f3cdb99b411ac5',
        'corrected_sha256': 'af80c3bca98819d3d70e092637d3ed4e32b2c0f5d39188a7da68bff99332256c',
        'replacements': [
            ['Largest-degree codegree8 requires rank at least46.',
             'Largest-degree codegree 8 requires rank at least 45.'],
            ['Odd dimension excluded below rank209.',
             'Odd dimension excluded through rank 44.'],
        ],
    },
    {
        'path': 'engine_src/nonsquare.cpp',
        'original_sha256': '6172185086208f6dee8ca9e1c3a7d91a2dae77947b4f0d78ae9970c8b349616a',
        'corrected_sha256': '210ffc794eb9c2066630c66072734b1a0146025b73e27d449edb47c958723eb1',
        'replacements': [
            ['codegree eight requires rank at least 46',
             'codegree eight requires rank at least 45'],
        ],
    },
]


def digest(data):
    return sha256(data).hexdigest()


def normalized_python(data, replacements):
    tree = ast.parse(data.decode('utf-8'))
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            for before, after in replacements:
                node.value = node.value.replace(after, before)
    return ast.dump(tree, include_attributes=False)


def apply_scope_correction(source):
    """Compatible with the frozen extractor; accept only the bound source states."""
    source = Path(source)
    reports = []
    for fix in CORRECTIONS:
        path = source / fix['path']
        original = path.read_bytes()
        allowed = {fix['original_sha256'], fix['corrected_sha256']}
        if 'previous_corrected_sha256' in fix:
            allowed.add(fix['previous_corrected_sha256'])
        if digest(original) not in allowed:
            raise ValueError('Unexpected producer source: ' + fix['path'])
        corrected = original
        for before, after in fix['replacements']:
            old, new = before.encode(), after.encode()
            if corrected.count(old) == 1 and corrected.count(new) == 0:
                corrected = corrected.replace(old, new)
            elif corrected.count(old) == 0 and corrected.count(new) == 1:
                continue
            else:
                raise ValueError('Scope correction is not unique: ' + fix['path'])
        if digest(corrected) != fix['corrected_sha256']:
            raise ValueError('Corrected source digest mismatch: ' + fix['path'])
        if path.suffix == '.py':
            if normalized_python(original, fix['replacements']) != normalized_python(corrected, fix['replacements']):
                raise ValueError('Executable Python structure changed: ' + fix['path'])
            criterion = 'Python AST identical after normalizing only the designated prose/diagnostic strings'
        else:
            normalized_before, normalized_after = original, corrected
            for before, after in fix['replacements']:
                normalized_before = normalized_before.replace(after.encode(), before.encode())
                normalized_after = normalized_after.replace(after.encode(), before.encode())
            if normalized_before != normalized_after:
                raise ValueError('C++ bytes changed outside the designated diagnostic string')
            criterion = 'C++ bytes identical except the designated diagnostic string literal'
        if corrected != original:
            path.write_bytes(corrected)
        reports.append(dict(path=fix['path'], before_sha256=digest(original),
                            corrected_sha256=digest(corrected), criterion=criterion,
                            status='already corrected' if corrected == original else 'corrected',
                            passed=True))
    return reports


def install_overlay(supplement, current_source=None):
    """Install only in a temporary extraction; the frozen source ZIP is untouched."""
    target = Path(supplement) / 'scope_correction.py'
    current_source = Path(current_source or __file__)
    content = current_source.read_bytes()
    before = target.read_bytes()
    if digest(before) not in {HISTORICAL_OVERLAY_SHA256, digest(content)}:
        raise ValueError('Unexpected extracted historical scope overlay')
    if before != content:
        target.write_bytes(content)
    return dict(installed_sha256=digest(content), historical_overlay_sha256=HISTORICAL_OVERLAY_SHA256)


def check_overlay(root):
    """Check exact bytes, idempotence, prior-overlay compatibility and extraction."""
    root = Path(root)
    packed = (root / 'census/source.zip').read_bytes()
    if digest(packed) != SOURCE_SHA256:
        raise ValueError('Frozen source archive changed')
    with ZipFile(BytesIO(packed)) as outer:
        reference = outer.read('supplement/census/reference-census.zip')
        supplement_files = {name[len('supplement/'):]: outer.read(name)
                            for name in outer.namelist() if not name.endswith('/')}
    if digest(reference) != REFERENCE_SHA256:
        raise ValueError('Historical reference archive changed')
    with TemporaryDirectory(prefix='rank45-scope-') as temporary:
        work = Path(temporary)
        with ZipFile(BytesIO(reference)) as archive:
            original_files = {fix['path']: archive.read('source/' + fix['path']) for fix in CORRECTIONS}
        direct = work / 'direct'
        for name, content in original_files.items():
            target = direct / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(content)
        changes = apply_scope_correction(direct)
        before = {name: (direct / name).read_bytes() for name in original_files}
        repeated = apply_scope_correction(direct)
        if any((direct / name).read_bytes() != content for name, content in before.items()):
            raise ValueError('The scope overlay is not idempotent')
        previous = work / 'previous'
        for fix in CORRECTIONS:
            content = original_files[fix['path']]
            old, new = fix['replacements'][0]
            content = content.replace(old.encode(), new.encode())
            target = previous / fix['path']
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(content)
        apply_scope_correction(previous)
        if any((previous / name).read_bytes() != content for name, content in before.items()):
            raise ValueError('Prior and original source states produce different corrections')
        supplement = work / 'supplement'
        for name, content in supplement_files.items():
            target = supplement / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(content)
        installation = install_overlay(supplement)
        code = ('import hashlib,json,verify\n'
                'with verify.producer_sources() as work:\n'
                '    p=work/"source/run.py"\n'
                '    b=p.read_bytes()\n'
                '    print(json.dumps({"run_sha256":hashlib.sha256(b).hexdigest(),'
                '"current_scope_present":b"Odd dimension excluded through rank 44." in b,'
                '"stale_scope_absent":b"Odd dimension excluded below rank209." not in b}))\n')
        run = subprocess.run([sys.executable, '-B', '-c', code], cwd=supplement,
                             check=True, capture_output=True, text=True)
        automatic = json.loads(run.stdout)
        if automatic != dict(run_sha256=CORRECTIONS[1]['corrected_sha256'],
                             current_scope_present=True, stale_scope_absent=True):
            raise ValueError('The public producer extractor did not apply the current overlay')
    return dict(status='passed', changes=changes, idempotence_passed=True,
                previous_overlay_compatibility_passed=True,
                automatic_extraction_overlay_passed=True, automatic_extraction=automatic,
                installation=installation, historical_source_archive_byte_identical=True,
                source_archive_sha256=SOURCE_SHA256,
                historical_reference_archive_byte_identical=True,
                reference_archive_sha256=REFERENCE_SHA256,
                search_expressions_changed=False, fresh_native_census_run=False,
                scope='Only the four designated prose/diagnostic strings change; historical sources, manifests and receipts remain byte-identical.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', nargs='?', type=Path, help='extracted producer source directory')
    parser.add_argument('--check', action='store_true', help='check the packaged overlay without executing the census')
    args = parser.parse_args()
    if args.check:
        if args.source:
            parser.error('--check takes no source directory')
        report = check_overlay(Path(__file__).resolve().parents[1])
    elif args.source:
        report = apply_scope_correction(args.source)
    else:
        parser.error('provide a source directory, or use --check')
    print(json.dumps(report, indent=2))
