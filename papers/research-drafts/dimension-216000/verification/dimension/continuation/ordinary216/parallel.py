#!/usr/bin/env python3
"""Resume exact, independent parts of the ordinary 216000-square search on Linux.

The patch affects only scheduling. The single-stream sources remain available
through verify.py. A checkpoint is eligible only after both programs exit
successfully. To validate a branch the sorted graph multiset, including all
duplicates, must match its reference when supplied, and all moment tests run.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager
import fcntl
from hashlib import sha256
import gzip
import json
import os
from pathlib import Path
import re
import signal
import subprocess as sp
import sys
import tempfile
import threading
import time

import verify

ROOT = Path(__file__).resolve().parent
BRANCHES = {'empty': ('N', 'empty'), 'active': ('P', 'profiles'),
            'reflected': ('N', 'profiles')}
ON = threading.Event()
children = set()
lock = threading.Lock()

def stop():
    ON.set()
    with lock:
        for proc in children:
            if proc.poll() is None:
                try:
                    proc.terminate()
                except ProcessLookupError:
                    pass

@contextmanager
def child(cmd, **kw):
    with lock:
        if ON.is_set():
            raise InterruptedError("Search stopped")
        proc = sp.Popen(cmd, **kw)
        children.add(proc)
    try:
        yield proc
    finally:
        if proc.poll() is None:
            proc.terminate()
        proc.wait()
        with lock:
            children.discard(proc)

def design(case, parts):
    src = (ROOT / case / 'orbit.cpp').read_text()
    def change(s, old, new):
        if s.count(old) != 1:
            raise RuntimeError(f"Unrecognized source marker {old}")
        return s.replace(old, new)
    src = change(src, 'else merge(p);', (ROOT / 'split.inc').read_text())
    src = change(src, 'namespace rows {', f'''
namespace rows {{
constexpr unsigned PARTS = {parts};
unsigned part_index = PARTS;
''')
    src = change(src, 'if (argc != 2) return 2;', '''
    if (argc != 2 && argc != 3) return 2;
    if (argc == 3) rows::part_index = std::stoul(argv[2]);
    if ((std::string(argv[1])=="profiles" || std::string(argv[1])=="empty")
            && rows::part_index >= rows::PARTS) return 2;
''')
    return src

def field(path):
    return sha256(path.read_bytes()).hexdigest()

def write_json(dst, data):
    tmp = dst.with_suffix('.tmp')
    tmp.write_text(json.dumps(data, sort_keys=True, indent=2) + '\n')
    tmp.replace(dst)

def stamp(work, name, parts, src, sanitizer):
    compiler = os.environ.get('CXX', 'g++')
    version = sp.check_output([compiler, '--version'])
    key = {'branch': name, 'parts': parts, 'sanitizer': sanitizer,
           'compiler': compiler, 'version': version.decode().splitlines()[0],
           'sha256_source': sha256(src.encode()).hexdigest(),
           'sha256_driver': field(ROOT/'verify.py'),
           'sha256_parallel': field(Path(__file__).resolve())}
    digest = sha256(json.dumps(key, sort_keys=True).encode()).hexdigest()
    folder = work / name / digest[:20]
    folder.mkdir(parents=True, exist_ok=True)
    return folder, key


def valid(folder, i, key):
    base = folder / f'part-{i:05d}'
    out = base.with_suffix('.dat')
    try:
        meta = json.loads(base.with_suffix('.json').read_text())
        if (meta['run'] == key and meta['index'] == i and
                meta['sha256'] == field(out) and
                meta['graphs'] == len(out.read_bytes().splitlines())):
            return meta
    except (KeyError, ValueError, OSError):
        pass
    return None

def piece(exe, mode, i, folder, key):
    if ON.is_set():
        raise InterruptedError('Stopped before next part')
    base = folder / f'part-{i:05d}'
    start = time.monotonic()
    temp = base.with_suffix('.pending')
    profilelog = base.with_suffix('.producer')
    graphlog = base.with_suffix('.graphs')
    with temp.open('wb') as out, profilelog.open('wb') as p_log, graphlog.open('wb') as g_log:
        with child([exe, mode, str(i)], stdout=sp.PIPE, stderr=p_log) as p:
            with child([exe, 'graphs'], stdin=p.stdout, stdout=out, stderr=g_log) as g:
                p.stdout.close()
                if g.wait():
                    raise RuntimeError(f'Graph exit {g.returncode}, see {graphlog}')
            if p.wait():
                raise RuntimeError(f'Producer exit {p.returncode}, see {profilelog}')
    p_counts = re.findall(rb' profiles=(\d+)$', profilelog.read_bytes(), re.M)
    g_counts = re.findall(rb'^pr (\d+) pref .* graphs (\d+) raw \d+$', graphlog.read_bytes(), re.M)
    if len(p_counts) != 2 or not g_counts:
        raise RuntimeError(f'Missing final counts on part {i}')
    profiles, graphs = map(int, g_counts[-1])
    data = temp.read_bytes()
    if profiles != sum(map(int, p_counts)) or graphs != data.count(b'\n'):
        raise RuntimeError(f'Pipeline mismatch on part {i}')
    meta = {'index': i, 'run': key, 'profiles': profiles, 'graphs': graphs,
            'sha256': sha256(data).hexdigest(),
            'seconds': round(time.monotonic() - start, 2)}
    temp.replace(base.with_suffix('.dat'))
    write_json(base.with_suffix('.json'), meta)
    return meta

def solve(name, args):
    case, mode = BRANCHES[name]
    src = design(case, args.parts)
    folder, key = stamp(args.work.resolve(), name, args.parts, src, args.sanitize)
    print('Branch', name, 'directory', folder, flush=True)
    with (folder / 'run.lock').open('a') as file_lock:
        try:
            fcntl.flock(file_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f'Another job is using {folder}') from exc
        if (folder/'complete.json').is_file():
            (folder/'complete.json').replace(folder/'prior-run.json')
        write_json(folder / 'run.json', key)
        path = folder / 'split.cpp'
        path.write_text(src)
        exe = folder / 'split'
        verify.build(path, exe, args.sanitize)
        missing = [i for i in range(args.parts) if valid(folder, i, key) is None]
        count = args.parts-len(missing)
        print('Reused', count, 'parts of', args.parts, 'jobs', args.jobs, flush=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            try:
                workers = [pool.submit(piece, exe, mode, i, folder, key) for i in missing]
                for item in as_completed(workers):
                    t = item.result()
                    count += 1
                    print(f"[{count}/{args.parts}] part {t['index']}  "
                          f"{t['profiles']} profiles  {t['graphs']} graphs  "
                          f"{t['seconds']} s", flush=True)
            except BaseException:
                stop()
                raise
        lines = []
        profiles = 0
        for i in range(args.parts):
            t = valid(folder, i, key)
            if not t:
                raise RuntimeError(f'Part {i} did not validate')
            profiles += t['profiles']
            lines.extend((folder / f'part-{i:05d}.dat').read_bytes().splitlines(True))
        data = folder / 'graphs.dat'
        data.write_bytes(b''.join(sorted(lines)))
        del lines
        checkpoint = ROOT / case / (mode+'.gz')
        if checkpoint.is_file():
            with gzip.open(checkpoint, 'rb') as f:
                if data.read_bytes() != b''.join(sorted(f)):
                    raise RuntimeError(f'Graph multiset differs from {checkpoint}')
            print('Reference graph multiset matched.', flush=True)
        else:
            print('No reference for this branch in this release. Retaining generated data.', flush=True)
        digest = field(data)
        expected = {'active': 48_086_848, 'empty': 145}
        if name in expected and profiles != expected[name]:
            raise RuntimeError('Unexpected number of generated profiles')
        print('Profiles', profiles, 'graphs', data.read_bytes().count(b'\n'),
              'SHA256', digest, flush=True)
        with tempfile.TemporaryDirectory(dir=folder) as scratch:
            verify.check(case, exe, data, Path(scratch))
        write_json(folder/'complete.json', {'run': key, 'profiles': profiles,
            'sha256_graphs': digest, 'matched_reference': checkpoint.is_file(),
            'moments': field(ROOT/case/'moments.py')})

def main():
    if not __debug__:
        raise SystemExit('Enable Python assertions and remove PYTHONOPTIMIZE')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--branch', choices=list(BRANCHES) + ['all'], default='empty')
    cli.add_argument('--jobs', type=int, default=max(1, min(4, len(os.sched_getaffinity(0))//2)))
    cli.add_argument('--parts', type=int, default=64)
    cli.add_argument('--work', type=Path, default=Path.cwd()/'local-work')
    cli.add_argument('--sanitize', action='store_true')
    args = cli.parse_args()
    if not 1 <= args.jobs <= args.parts <= 8192:
        cli.error('Need 1 <= jobs <= parts <= 8192')
    for name in BRANCHES if args.branch == 'all' else [args.branch]:
        solve(name, args)

if __name__ == '__main__':
    def interrupted(*unused):
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM, interrupted)
    try:
        main()
    except KeyboardInterrupt:
        stop()
        raise SystemExit('Interrupted. Rerun with the same part count to reuse finished parts.')

