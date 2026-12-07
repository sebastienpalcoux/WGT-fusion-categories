#!/usr/bin/env python3
"""Verify task/receipt/raw-row/import identities without rerunning the producer.

Usage: python3 checks/coverage.py [--root PACKAGE_ROOT] [--report OUTSIDE_REPORT]
The frozen source and raw census are read from the package containers.
This checks finite recorded accounting, not mathematical source correctness.
Temporary extraction is removed on completion; the package is not changed.
"""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import gzip
import hashlib
import importlib
import json
from pathlib import Path
import re
import sys
import tempfile
from io import BytesIO
from zipfile import ZipFile


def encode(x):
    return json.dumps(x, sort_keys=True, separators=(',', ':')).encode()


def sha(x):
    return hashlib.sha256(x).hexdigest()


def main(reference, source, formal):
    preparation = json.loads((reference/'preparation.json').read_text())
    structural = preparation['structural']
    assert structural['status'] == 'complete'
    preflight_sha256 = sha(encode(structural))
    source_hashes = {path: sha((source/path).read_bytes())
                     for path in preparation['source_sha256']}
    assert source_hashes == preparation['source_sha256']
    for directory in (source, source/'engine', source/'engine_src', source/'phase-mass'):
        sys.path.insert(0, str(directory.resolve()))
    nonsquare = importlib.import_module('nonsquare')
    totals = Counter()
    ranks = []
    raw_rows = []
    max_prefix_value = 0
    seen_rows = set()
    for rank in range(1, 45):
        directory = reference/'ranks'/f'{rank:02d}'
        manifest = json.loads((directory/'manifest.json').read_text())
        tasks = manifest['tasks']
        assert manifest['rank'] == rank
        assert manifest['sha256'] == sha(encode({k:v for k,v in manifest.items() if k!='sha256'}))
        assert manifest['partition_sha256'] == sha(encode(tasks))
        assert manifest['preflight_sha256'] == preflight_sha256, rank
        assert manifest['source_sha256'] == source_hashes, rank
        expected_ns = [task for task in tasks if task['q']>1]
        generated_ns = nonsquare.tasks(rank)
        assert generated_ns == expected_ns, rank
        for task in generated_ns:
            prefix = task.get('prefix', [task['B']])
            assert len(prefix)<=rank-3
            assert all(0<x<2**64 for x in prefix)
            max_prefix_value = max(max_prefix_value, *prefix)
        receipts = [json.loads(line) for line in (directory/'receipts.jsonl').read_text().splitlines()]
        assert len(receipts) == len(tasks)
        assert sorted(r['index'] for r in receipts) == list(range(len(tasks)))
        receipt_by_id = {r['index']:r for r in receipts}
        grouped_hash = defaultdict(hashlib.sha256)
        grouped_count = defaultdict(Counter)
        grouped_reasons = defaultdict(Counter)
        grouped_survivors = defaultdict(list)
        for line in gzip.decompress((directory/'raw-census.jsonl.gz').read_bytes()).splitlines():
            r,index,backend,reason,row = json.loads(line)
            assert r == rank and 0<=index<len(tasks)
            assert backend in ('native','exact')
            assert len(row)==rank and row==sorted(row) and row.count(1)==1
            task=tasks[index]
            q,root=task['q'],task['B']*row[-1]
            assert root>0 and q>0 and all(q%(t*t) for t in range(2,q+1))
            assert sum(d*d for d in row)==q*root*root
            assert all(root%d==0 for d in row)
            if q>1:
                assert row.count(row[-1])==task['m']
            prefix=task.get('prefix',[task['B']])
            assert [root//d for d in reversed(row[1:])][:len(prefix)]==prefix
            key=(q,root,tuple(row[1:]))
            assert key not in seen_rows
            seen_rows.add(key)
            raw_rows.append(key)
            grouped_hash[index].update(encode([backend,reason,row])+b'\n')
            grouped_count[index][backend]+=1
            if reason is None:
                grouped_survivors[index].append(row)
            else:
                grouped_reasons[index][reason]+=1
        for index,receipt in receipt_by_id.items():
            assert receipt['manifest_sha256']==manifest['sha256']
            assert receipt['native_exit']==0 and receipt['exact_continuations_exhausted'] is True
            assert receipt['native']+receipt['exact_rows']==receipt['profiles']
            assert grouped_count[index]['native']==receipt['native']
            assert grouped_count[index]['exact']==receipt['exact_rows']
            assert grouped_hash[index].hexdigest()==receipt['raw_records_sha256']
            assert dict(grouped_reasons[index])==receipt['excluded']
            assert grouped_survivors[index]==receipt['survivors']
            task=tasks[index]
            expected=(f'DONE nodes={receipt["nodes"]} profiles={receipt["native"]} exact={receipt["handoffs"]}'
                      if task['q']==1 else
                      f'rank {rank}, q {task["q"]}, B {task["B"]}, multiplicity {task["m"]}, '
                      f'nodes {receipt["nodes"]}, candidates {receipt["native"]}, exact {receipt["handoffs"]}')
            assert receipt['native_completion']==expected
            totals.update({k:receipt[k] for k in ('nodes','native','handoffs','exact_rows','profiles')})
        summary=json.loads((directory/'summary.json').read_text())
        assert summary['status']=='complete' and summary['missing_tasks']==[]
        assert summary['tasks']==summary['completed']==len(tasks)
        assert summary['raw_census_sha256']==sha((directory/'raw-census.jsonl.gz').read_bytes())
        assert summary['manifest_sha256']==manifest['sha256']
        ranks.append({'rank':rank,'tasks':len(tasks),'nonsquare_tasks':len(generated_ns),
                      'records':sum(r['profiles'] for r in receipts),
                      'empty_tasks':sum(r['profiles']==0 for r in receipts)})
    pattern=r'CensusRow\.packed (\d+) (\d+) (\d+) (\d+), \.(\w+) ([0-9 ]+)⟩'
    packed_rows=[]
    chunks={}
    part_files=sorted((formal/'Rank45/CensusData').glob('Part*.lean'))
    chunk_pattern=(r'def rows(\d+) : List CensusEntry := \[(.*?)\]\s*'
                   r'def chunk\1 : VerifiedCensusChunk :=\s*'
                   r'⟨rows\1, (\d+), rfl, by decide \+kernel⟩')
    for file in part_files:
        for number,body,size in re.findall(chunk_pattern,file.read_text(),flags=re.S):
            entries=[]
            for q,root,length,words,tag,args in re.findall(pattern,body):
                word=int(words)
                classes=[]
                for _ in range(int(length)):
                    word,pair=divmod(word,2**40)
                    degree,multiplicity=divmod(pair,64)
                    assert degree>1 and multiplicity>0
                    classes.append((degree,multiplicity))
                assert word==0 and len({d for d,m in classes})==len(classes)
                expanded=tuple(sorted(d for d,m in classes for _ in range(m)))
                entries.append((int(q),int(root),expanded))
            assert len(entries)==int(size)
            assert int(number) not in chunks
            chunks[int(number)]=entries
    index=(formal/'Rank45/Census.lean').read_text()
    imports=re.findall(r'^import Rank45\.CensusData\.(Part\d+)$',index,flags=re.M)
    assert imports==[p.stem for p in part_files]
    match=re.search(r'def censusChunks : List VerifiedCensusChunk := \[(.*?)\]',index,flags=re.S)
    assert match is not None
    order=[int(x) for x in re.findall(r'CensusData\.chunk(\d+)',match.group(1))]
    assert order==sorted(chunks)==list(range(285))
    assert ('def archivedRows : List CensusRow := censusChunks.flatMap '
            '(fun chunk => chunk.entries.map CensusEntry.row)') in ' '.join(index.split())
    for number in order:
        packed_rows.extend(chunks[number])
    assert packed_rows==raw_rows
    assert len(raw_rows)==len(seen_rows)==18199
    result={'status':'passed','scope':'Regenerated nonsquare partitions, all recorded task accounting, and exact full-multiset import. No native producer or Lean kernel execution; no source-correctness claim from finite tests.',
            'all_tasks':sum(r['tasks'] for r in ranks),
            'regenerated_nonsquare_tasks':sum(r['nonsquare_tasks'] for r in ranks),
            'empty_tasks':sum(r['empty_tasks'] for r in ranks),
            'raw_rows_equal_packed_rows_in_order':len(raw_rows),
            'packed_source_files':len(part_files),'indexed_chunks':len(chunks),
            'archivedRows_index_checked':True,'max_nonsquare_worker_prefix':max_prefix_value,
            'preparation_structural_sha256':preflight_sha256,
            'preflight_bound_rank_manifests':len(ranks),
            'preparation_sources_match_reviewed_files':True,
            'native_counter_totals':dict(totals),'source_sha256':source_hashes,'ranks':ranks,
            'fresh_native_producer':False,'fresh_lean_kernel':False}
    return result


def audit_package(root):
    source_zip=(root/'census/source.zip').read_bytes()
    project_zip=(root/'lean/project.zip').read_bytes()
    assert sha(source_zip)=='5e9d857ee5491e3b988f7d48fb6d7d3953ce60ff9663db143ca553f364e47202', 'Unexpected census source container'
    assert sha(project_zip)=='87c1e16a28606a141e90db146a964f0b5ddcdbb24698ed149a3b20d8fa7560c1', 'Unexpected formal source container'
    with ZipFile(BytesIO(source_zip)) as source_archive:
        reference_zip=source_archive.read('supplement/census/reference-census.zip')
    assert sha(reference_zip)=='930547c7156974c7b6af6c52025c61bd93de01014f10c766d166a16bd4753ffc', 'Unexpected raw census archive'
    sys.dont_write_bytecode=True
    with tempfile.TemporaryDirectory(prefix='rank45-coverage-') as temporary:
        temp=Path(temporary)
        reference=temp/'reference'
        for content,destination,select in [
                (reference_zip,reference,lambda name: True),
                (project_zip,temp,lambda name: ('/Rank45/CensusData/Part' in name and name.endswith('.lean')) or name=='project/Rank45/Census.lean')]:
            with ZipFile(BytesIO(content)) as archive:
                for info in archive.infolist():
                    if info.is_dir() or not select(info.filename):
                        continue
                    relative=Path(info.filename)
                    if relative.is_absolute() or '..' in relative.parts:
                        raise ValueError('Unsafe archive member')
                    path=destination/relative
                    path.parent.mkdir(parents=True,exist_ok=True)
                    path.write_bytes(archive.read(info))
        result=main(reference,reference/'source',temp/'project')
    result['container_sha256']={'census/source.zip':sha(source_zip),
        'lean/project.zip':sha(project_zip),'reference-census.zip':sha(reference_zip)}
    result['mathematical_source_review']='Separate conventional argument; not established by this accounting check.'
    result['global_C_proved']=False
    result['checked_at_utc']=datetime.now(timezone.utc).isoformat()
    result['script_sha256']=sha(Path(__file__).read_bytes())
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument('--report',type=Path)
    args=parser.parse_args()
    root=args.root.resolve()
    if args.report is not None:
        report=args.report.resolve()
        if report==root or root in report.parents:
            parser.error('--report must be outside the package directory')
    result=audit_package(root)
    text=json.dumps(result,indent=2,sort_keys=True)+'\n'
    if args.report is not None:
        report.write_text(text)
    else:
        print(text,end='')
