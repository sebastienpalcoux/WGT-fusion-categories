"""Shared checks for the portable rank45 package; Python standard library only."""
from __future__ import annotations

from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import stat
import subprocess
import sys
from zipfile import ZipFile, BadZipFile

REQUIRED = frozenset({
    'compact.tex', 'compact.pdf', 'expanded.tex', 'expanded.pdf', 'overview.pdf', 'diagram.pdf',
    'revision.tex', 'revision.pdf', 'README.md',
    'lean/check.py', 'lean/README.md', 'lean/scope.md', 'lean/project.zip',
    'census/check.py', 'census/README.md', 'census/source.zip', 'census/corrections.json', 'census/scope.py',
    'checks/common.py', 'checks/verify.py', 'checks/README.md', 'checks/history.zip',
    'checks/recovery.zip', 'checks/source/build_proof.py', 'checks/source/proof.json',
    'checks/results/current.json', 'checks/config.json', 'checks/sha256.txt',
    'checks/release.json', 'checks/coverage.md', 'checks/coverage.py',
    'checks/independent.py', 'checks/results/coverage.json', 'checks/results/independent.json',
    'checks/source/starts.py', 'checks/results/starts.json', 'checks/referee.zip',
    'checks/source/terminal.py', 'checks/results/terminal.json',
    'checks/referee.py', 'checks/results/referee.json', 'checks/results/scope.json',
})
CONTAINERS = {
    'project': ('lean/project.zip', 'project/', 2728),
    'source': ('census/source.zip', 'supplement/', 19),
    'history': ('checks/history.zip', 'history/', 140),
    'recovery': ('checks/recovery.zip', 'Rank45_Coverage_Recovery_Evidence/', 99),
}
ORIGINAL_MANIFEST = '0900f669cdfabbf2a96ec3ed42a76281f3007eb8f2290f14b6ac26380073adb4'
SOURCE_IDENTITY = '5e9d857ee5491e3b988f7d48fb6d7d3953ce60ff9663db143ca553f364e47202'
NATIVE_IDENTITY = '930547c7156974c7b6af6c52025c61bd93de01014f10c766d166a16bd4753ffc'
RECOVERY_IDENTITY = '76fc22b16c010d3cc549556537f9ff1da3c6d919a69ef15ac64d7d424f129129'
FAMILIES = {'mass': 9992, 'principal': 5922, 'primeSquare': 2013, 'isolatedTriple': 28, 'trace': 244}
WORK_PREFIXES = ('lean/work/', 'census/work/')
TOOLCHAIN = 'leanprover/lean4:v4.19.0'


class CheckError(Exception):
    pass


def require(condition, message):
    if not condition:
        raise CheckError(message)


def digest(data):
    return sha256(data).hexdigest()


def file_digest(path):
    return digest(Path(path).read_bytes())


def safe_name(name):
    path = PurePosixPath(name)
    require(name and path.parts and '\\' not in name and '\x00' not in name and not path.is_absolute()
            and '..' not in path.parts and ':' not in path.parts[0], 'Unsafe path: ' + name)
    return name


def parse_manifest(data, label):
    result = {}
    for line in data.decode('utf-8').splitlines():
        if not line.strip():
            continue
        pieces = line.split('  ', 1)
        require(len(pieces) == 2 and re.fullmatch('[0-9a-f]{64}', pieces[0]),
                'Malformed checksum line in ' + label)
        expected, name = pieces
        safe_name(name)
        require(name not in result, 'Duplicate manifest path: ' + name)
        result[name] = expected
    return result


def read_zip(data, label, root='', depth=0):
    require(depth <= 8, 'Unexpected nested-archive depth: ' + label)
    members, nested = {}, 1
    with ZipFile(BytesIO(data)) as archive:
        seen = set()
        for info in archive.infolist():
            name = safe_name(info.filename)
            require(name not in seen, 'Duplicate ZIP member: ' + label + '!' + name)
            seen.add(name)
            require(not stat.S_ISLNK(info.external_attr >> 16), 'ZIP symlink is not permitted: ' + name)
            require(name.startswith(root), 'Wrong ZIP root: ' + label + '!' + name)
            if info.is_dir():
                continue
            relative = name[len(root):]
            safe_name(relative)
            content = archive.read(info)  # Reading each full member checks its CRC.
            members[relative] = content
            if name.lower().endswith('.zip'):
                _, count = read_zip(content, label + '!' + name, depth=depth + 1)
                nested += count
    return members, nested


def check_manifests(files, label):
    manifests, bound = 0, 0
    for name, content in files.items():
        if PurePosixPath(name).name != 'SHA256SUMS':
            continue
        prefix = name[:-len('SHA256SUMS')]
        expected = parse_manifest(content, label + '!' + name)
        actual = {n[len(prefix):]: data for n, data in files.items()
                  if n.startswith(prefix) and n != name}
        require(set(expected) == set(actual), 'Incomplete manifest membership: ' + label + '!' + name)
        for member, value in expected.items():
            require(digest(actual[member]) == value, 'Checksum mismatch: ' + label + '!' + prefix + member)
        manifests += 1
        bound += len(expected)
    return {'manifests': manifests, 'bindings': bound}


def check_outer(root):
    require(root.is_dir(), 'Package directory is missing: ' + str(root))
    actual = {}
    for path in root.rglob('*'):
        name = path.relative_to(root).as_posix()
        if name.startswith(WORK_PREFIXES):
            continue
        require(not path.is_symlink(), 'Payload symlink is not permitted: ' + name)
        if path.is_file():
            actual[name] = path
    missing = REQUIRED - set(actual)
    require(not missing, 'Required package roles are missing: ' + ', '.join(sorted(missing)))
    expected = parse_manifest((root / 'checks/sha256.txt').read_bytes(), 'checks/sha256.txt')
    require(REQUIRED - {'checks/sha256.txt'} <= set(expected),
            'The manifest omits a fixed required role; editing the manifest cannot remove a requirement.')
    require(set(expected) == set(actual) - {'checks/sha256.txt'}, 'Outer manifest membership differs from the payload.')
    for name, value in expected.items():
        require(file_digest(actual[name]) == value, 'Outer checksum mismatch: ' + name)
    return len(expected)


def check_containers(root):
    config = json.loads((root / 'checks/config.json').read_text(encoding='utf-8'))
    require(config.get('formal_files') == 2729 and config.get('lean_files') == 2702,
            'The original complete formal distribution is required.')
    require(config.get('original_supplement_manifest_sha256') == ORIGINAL_MANIFEST,
            'Wrong original supplemental manifest identity.')
    loaded, bindings, zip_count = {}, {}, 0
    for key, (path, prefix, count) in CONTAINERS.items():
        binding = config[key]
        require(binding['path'] == path and binding['root'] == prefix and binding['files'] == count,
                'Required container role/root/count changed: ' + key)
        data = (root / path).read_bytes()
        require(len(data) == binding['bytes'] and digest(data) == binding['sha256'],
                'Container identity mismatch: ' + path)
        files, nested = read_zip(data, path, prefix)
        require(len(files) == count, 'Missing or extra files in ' + path)
        loaded[key], bindings[key] = files, binding
        zip_count += nested
    require(bindings['source']['sha256'] == SOURCE_IDENTITY, 'The frozen source ZIP changed.')
    require(bindings['recovery']['sha256'] == RECOVERY_IDENTITY, 'The original recovery dossier changed.')
    project, history = loaded['project'], loaded['history']
    require('source/Computation_Source.zip' not in project, 'The source ZIP must be supplied once, in census/source.zip.')
    require(not any(name.startswith('formal/') for name in history), 'Formal sources must not be duplicated in history.zip.')
    original = dict(history)
    for name, content in project.items():
        require('formal/' + name not in original, 'Reconstruction collision: ' + name)
        original['formal/' + name] = content
    original['formal/source/Computation_Source.zip'] = (root / 'census/source.zip').read_bytes()
    require(len(original) == 2869 and sum(n.startswith('formal/') for n in original) == 2729
            and sum(n.startswith('formal/') and n.endswith('.lean') for n in original) == 2702,
            'The reconstructed original supplement is incomplete.')
    require(digest(original['SHA256SUMS']) == ORIGINAL_MANIFEST, 'The preserved original manifest changed.')
    original_checks = check_manifests(original, 'reconstructed original supplement')
    source_checks = check_manifests(loaded['source'], 'census/source.zip')
    recovery_checks = check_manifests(loaded['recovery'], 'checks/recovery.zip')
    require(original_checks['manifests'] and source_checks['manifests'] and recovery_checks['manifests'],
            'A required original/source/recovery manifest is absent.')
    native = loaded['source']['census/reference-census.zip']
    require(digest(native) == NATIVE_IDENTITY, 'The frozen native reference census changed.')
    native_files, _ = read_zip(native, 'reference-census.zip')
    preparation = json.loads(native_files['preparation.json'])
    for name, expected in preparation['source_sha256'].items():
        require(digest(native_files['source/' + name]) == expected, 'Native producer source mismatch: ' + name)
    report = {
        'status': 'passed', 'containers': bindings, 'zip_archives_crc_checked': zip_count,
        'original_supplement_files': 2869, 'formal_files': 2729, 'lean_source_files': 2702,
        'original_supplement_manifest_sha256': ORIGINAL_MANIFEST,
        'native_reference_sha256': NATIVE_IDENTITY,
        'native_source_hashes_checked': len(preparation['source_sha256']),
        'original_manifest_checks': original_checks, 'source_manifest_checks': source_checks,
        'recovery_manifest_checks': recovery_checks,
        'fresh_kernel_build': False, 'fresh_census_run': False,
    }
    return {'root': root, 'original': original, 'project': project, 'source': loaded['source'],
            'report': report}


def protected_statement(text, label):
    position = text.index('\\label{' + label + '}')
    start = text.rfind('\\begin{', 0, position)
    kind = text[start + 7:text.index('}', start)]
    end = '\\end{' + kind + '}'
    return text[start:text.index(end, position) + len(end)]


def check_release(root):
    """Bind the source/evidence release cited in the two standalone papers."""
    path = root / 'checks/release.json'
    data = path.read_bytes()
    release = json.loads(data)
    require(release.get('format') == 'rank45-source-release-v1' and
            release.get('release') == 'rank45-2026-11-29', 'Unknown source release.')
    required = {
        'lean/project.zip', 'census/source.zip', 'checks/history.zip', 'checks/recovery.zip',
        'census/corrections.json', 'checks/coverage.md', 'checks/coverage.py',
        'checks/independent.py', 'checks/results/coverage.json', 'checks/results/independent.json',
        'checks/source/starts.py', 'checks/results/starts.json', 'checks/referee.zip',
        'checks/source/terminal.py', 'checks/results/terminal.json',
        'census/scope.py', 'checks/results/scope.json', 'checks/referee.py', 'checks/results/referee.json',
    }
    require(required <= set(release['files']), 'Source release omits a required source/evidence file.')
    for name, expected in release['files'].items():
        safe_name(name)
        require(file_digest(root / name) == expected, 'Source release identity mismatch: ' + name)
    referee, referee_zips = read_zip((root / 'checks/referee.zip').read_bytes(), 'checks/referee.zip')
    require(set(referee) == {'2026-11-27.zip', '2026-11-28.zip'},
            'A required original referee attachment is absent.')
    require(digest(referee['2026-11-27.zip']) ==
            '7ce0894aca7cf8c31bb42c0729ebcbaa3ac97f3ef7941de7a39d987353b35ff9',
            'The preserved 27 November referee attachment changed.')
    require(digest(referee['2026-11-28.zip']) ==
            '8aad45e9de8f72fd9c301ae6f96c8822c1aa79bd76f4f43d4561cc47f9b1d8cc',
            'The supplied 28 November referee attachment changed.')
    previous, _ = read_zip(referee['2026-11-27.zip'], '27 November referee attachment')
    current, _ = read_zip(referee['2026-11-28.zip'], '28 November referee attachment')
    require({'rank45_audit/rank45_compact_referee.tex',
             'rank45_audit/rank45_expanded_referee_2026-11-27.tex',
             'rank45_audit/rank45_independent_audit.py',
             'rank45_audit/rank45_revision_checks.py'} <= set(previous),
            'The 27 November referee attachment is incomplete.')
    require({'audit rank45/rank45_compact_referee.tex',
             'audit rank45/rank45_expanded_referee_report.tex',
             'audit rank45/rank45_referee_check.py'} <= set(current),
            'The 28 November referee attachment is incomplete.')
    require((root / 'checks/referee.py').read_bytes() ==
            current['audit rank45/rank45_referee_check.py'],
            'The current referee checker differs from its supplied source.')
    identity = digest(data)
    for edition in ['compact', 'expanded']:
        manuscript = (root / (edition + '.tex')).read_text(encoding='utf-8')
        require(identity in manuscript and release['release'] in manuscript,
                'The standalone manuscript does not identify the current source release: ' + edition)
    return {'release': release['release'], 'manifest_sha256': identity,
            'source_and_evidence_files': len(release['files']),
            'original_referee_attachments_preserved': len(referee),
            'referee_files_crc_checked': len(previous) + len(current), 'status': 'passed'}


def check_alignment(root, state):
    raw = (root / 'checks/source/proof.json').read_bytes()
    spec = json.loads(raw)
    require(spec['rank_bound'] == 45 and spec['hypothetical_rank_max'] == 44, 'The target rank bound changed.')
    require([row['id'] for row in spec['arithmetic_inputs']] == ['P44', 'Plo', 'C'] and
            spec['formal_scope']['retained_stronger_arithmetic_inputs'] == ['P44', 'Plo', 'C'], 'Arithmetic inputs changed.')
    require(spec['formal_scope']['direct_coverage_input'] == 'H' and
            spec['formal_scope']['direct_coverage_predicate'] == 'Rank45Theory.SpecializedCoverage' and
            spec['formal_scope']['direct_rank_endpoint'] == 'Rank45Theory.conclusion_of_elementary_coverage' and
            spec['formal_scope']['stronger_arithmetic_C_asserted_by_this_revision'] is False,
            'The direct actual-data coverage endpoint is inconsistent.')
    require(b'theorem conclusion_of_elementary_coverage (coverage : SpecializedCoverage)' in
            state['project']['theory/Rank45Theory/ElementaryArchive.lean'] and
            b'Rank45Theory.conclusion_of_elementary_coverage' in
            state['project']['theory/DirectProofAudit.lean'],
            'The retained direct endpoint or its original dependency audit is missing.')
    require(spec['archive']['total'] == 18199 and spec['archive']['square'] == 7314
            and spec['archive']['nonsquare'] == 10885 and spec['archive']['certificate_chunks'] == 285,
            'Archive counts changed.')
    require({r['key']: r['count'] for r in spec['obstructions']} == FAMILIES, 'Assigned obstruction counts changed.')
    require(spec['formal_scope']['archive_exclusion_uses_arithmetic_inputs'] is False and
            spec['formal_scope']['planner_receipt_needed'] is False and
            spec['formal_scope']['fresh_kernel_build_this_revision'] is False and
            spec['coverage_recovery']['actual_data_necessity_already_proved'] is True and
            spec['coverage_recovery']['historical_run_remains_external'] is True,
            'Formal preservation/execution scope changed.')
    expected_edges = {('D', 'R'), ('D', 'S'), ('R', 'N'), ('S', 'N'), ('N', 'C'),
                      ('S', 'E'), ('C', 'Q'), ('E', 'Q')}
    require(set(map(tuple, spec['logical_dependencies'])) == expected_edges and
            set(map(tuple, spec['visual_edges'])) == expected_edges, 'Proof-stage dependencies changed.')
    require(set(spec['manuscripts']) == {'compact', 'expanded'}, 'Both manuscript bindings are required.')
    old = json.loads(state['original']['coverage_recovery_verification/REVISION_CHECKS.json'])
    for edition, pages in [('compact', 38), ('expanded', 59)]:
        binding = spec['manuscripts'][edition]
        require(binding['source'] == edition + '.tex' and binding['pdf'] == edition + '.pdf'
                and binding['pages'] == pages, 'Manuscript role or current pagination changed: ' + edition)
        for kind in ['source', 'pdf']:
            require(file_digest(root / binding[kind]) == binding[kind + '_sha256'], 'Stale manuscript binding: ' + edition)
        text = (root / binding['source']).read_text(encoding='utf-8')
        require(not any(t in text for t in ['BDPcore', '2611.00233', 'Prime factors of fusion-category dimensions']),
                'The excluded unpublished draft appears in ' + edition)
        labels = re.findall(r'\\label\{([^}]+)\}', text)
        require(len(labels) == len(set(labels)) and set(old['manuscripts'][edition]['original_labels']) <= set(labels),
                'A manuscript label is lost or duplicated: ' + edition)
        require(set(re.findall(r'\\(?:eqref|ref|pageref)\{([^}]+)\}', text)) <= set(labels),
                'Unresolved manuscript reference: ' + edition)
        for label, expected in old['manuscripts'][edition]['preserved_statement_sha256'].items():
            require(digest(protected_statement(text, label).encode()) == expected, 'Protected statement changed: ' + label)
    marker = ('proof_structure_sha256=' + digest(raw)).encode()
    for name in ['overview.pdf', 'diagram.pdf']:
        require(marker in (root / name).read_bytes(), 'Stale companion specification binding: ' + name)
    return {'status': 'passed', 'proof_structure_sha256': digest(raw), 'manuscripts': spec['manuscripts'],
            'companion_specification_bindings_checked': 2, 'rank_bound': 45,
            'direct_coverage_input': 'H', 'retained_stronger_arithmetic_inputs': ['P44', 'Plo', 'C'],
            'assigned_witness_counts': FAMILIES,
            'archive_occurrences': 18199, 'protected_statements_preserved': True}


def verify_package(root, preflight=False):
    root = Path(root).resolve()
    outer_count = None if preflight else check_outer(root)
    state = check_containers(root)
    state['report'].update({'package_root': str(root),
        'mode': 'container preflight' if preflight else 'package integrity and alignment',
        'outer_manifest_checked': not preflight, 'outer_manifest_bindings': outer_count,
        'fixed_required_roles': len(REQUIRED),
        'scope': 'File membership, original source identities, ZIP CRCs and manifest bindings. '
                 'These checks do not run Lean or establish the native census execution.'})
    if not preflight:
        state['report']['source_release'] = check_release(root)
        state['report']['alignment'] = check_alignment(root, state)
        state['report']['recorded_result_status'] = json.loads(
            (root / 'checks/results/current.json').read_text(encoding='utf-8')).get('status')
    return state


def write_files(files, target):
    target = Path(target)
    target.mkdir(parents=True, exist_ok=True)
    require(not target.is_symlink(), 'Refusing a symlink work directory: ' + str(target))
    for name, data in files.items():
        safe_name(name)
        path = target / name
        require(not any(p.is_symlink() for p in [path, *path.parents] if p != target.parent),
                'Refusing a symlink in the work path: ' + str(path))
        if path.exists():
            require(path.is_file() and path.read_bytes() == data,
                    'Existing work source differs; move the work directory aside before preparing: ' + str(path))
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    return target


def reconstruct_original(state, target):
    target = write_files(state['original'], target)
    # Check the actual restored bytes again before an old script is executed.
    files = {p.relative_to(target).as_posix(): p.read_bytes() for p in target.rglob('*') if p.is_file()}
    require(set(files) == set(state['original']), 'Unexpected reconstructed supplement membership.')
    check_manifests(files, 'restored original supplement')
    return target


def prepare_project(state):
    files = dict(state['project'])
    files['source/Computation_Source.zip'] = (state['root'] / 'census/source.zip').read_bytes()
    return write_files(files, state['root'] / 'lean/work/project')


def safe_report_path(root, path):
    path = Path(path).expanduser().resolve()
    if path.is_relative_to(root):
        require(path.relative_to(root).as_posix().startswith(WORK_PREFIXES),
                'Reports must be outside the immutable payload, or in lean/work/ or census/work/.')
    return path


def emit(result, root, report=None):
    encoded = json.dumps(result, indent=2, ensure_ascii=False, sort_keys=True) + '\n'
    if report:
        path = safe_report_path(root, report)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(encoded, encoding='utf-8')
    print(encoded, end='')


def run_logged(command, cwd, log, environment=None):
    log.parent.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
    if environment:
        env.update(environment)
    with log.open('w', encoding='utf-8') as output:
        code = subprocess.run(command, cwd=cwd, env=env, stdout=output, stderr=subprocess.STDOUT).returncode
    content = log.read_bytes()
    return {'exit_code': code, 'stdout_sha256': digest(content), 'stdout_bytes': len(content),
            'stdout_tail': content[-6000:].decode('utf-8', errors='replace')}


def lean_environment(project):
    """Check locally installed prerequisites; do not fetch a toolchain or package."""
    theory = project / 'theory'
    require((theory / 'lean-toolchain').read_text().strip() == TOOLCHAIN, 'Unexpected pinned Lean toolchain.')
    environment = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', ELAN_TOOLCHAIN=TOOLCHAIN,
                       GIT_TERMINAL_PROMPT='0', GIT_ALLOW_PROTOCOL='file')
    missing = []
    lean, lake, elan = shutil.which('lean'), shutil.which('lake'), shutil.which('elan')
    if not lean or not lake:
        return None, ['Lean and Lake must be installed and available on PATH.']
    if elan and any(os.path.samefile(p, elan) for p in [lean, lake]):
        listed = subprocess.run([elan, 'toolchain', 'list'], cwd=theory, env=environment,
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=20)
        installed = {line.split()[0] for line in listed.stdout.splitlines() if line.strip()}
        if listed.returncode or TOOLCHAIN not in installed:
            return None, ['The pinned Lean 4.19.0 toolchain is not locally installed; no download was attempted.']
    version = subprocess.run([lean, '--version'], cwd=theory, env=environment,
                             text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=20)
    if version.returncode or not re.search(r'\bversion 4\.19\.0\b', version.stdout):
        return None, ['The local Lean executable is not the required version 4.19.0.']
    manifest = json.loads((theory / 'lake-manifest.json').read_text())
    git = shutil.which('git')
    for item in manifest['packages']:
        if item.get('type') != 'git':
            continue
        folder = theory / manifest['packagesDir'] / item['name']
        if not git or not folder.is_dir():
            missing.append('Pinned dependency unavailable: ' + item['name'])
            continue
        head = subprocess.run([git, '-C', str(folder), 'rev-parse', 'HEAD'], env=environment,
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=20)
        if head.returncode or head.stdout.strip() != item['rev']:
            missing.append('Pinned dependency revision differs: ' + item['name'])
    if not (theory / '.lake/packages/mathlib/.lake/build/lib/lean/Mathlib.olean').is_file():
        missing.append('The pinned mathlib compiled cache is missing.')
    return (None, missing) if missing else (environment, [])


def report_error(error):
    print('Check failed: ' + str(error), file=sys.stderr)
    return 1


ERRORS = (CheckError, OSError, ValueError, KeyError, BadZipFile, subprocess.SubprocessError)
