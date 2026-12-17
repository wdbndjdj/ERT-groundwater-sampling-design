"""Build and replay the Maryland study in a NEW, independent directory.

The portable source tree has q1/bridge_md/release/ and q1/{challenge,
baselines,coverage,chemistry}/. Both the fit and verification paths are
offline. This driver never calls a downloader or the legacy ertio CLI.
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
from importlib.metadata import version
import io
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2]
RELEASE = 'q1/bridge_md/release'
LIST = RELEASE + '/allowlist.csv'
REF = RELEASE + '/reference.json'
NOISE = {'q1/baselines/spatial/diagnostics.csv': ('seconds', 'worker_peak_mib')}
THREADS = ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS',
           'NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS')


def check(test, reason):
    if not test:
        raise ValueError(reason)


def digest(data):
    return sha256(data).hexdigest()


def encode(data):
    return (json.dumps(data, sort_keys=True, indent=2, allow_nan=False)+'\n').encode()


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('xb') as f:
        f.write(data)
    check(path.read_bytes()==data, 'Write failed: '+path.name)


def safe(root, name):
    path = Path(name)
    check(name.startswith('q1/') and path.as_posix()==name and not path.is_absolute()
          and '..' not in path.parts and ':' not in name and '\\' not in name,
          'Invalid relative name in manifest')
    file = root / path
    check(file.resolve().is_relative_to(root),'Path leaves the package: '+name)
    return file


def allowlist(root, worktree=False):
    rows = list(csv.DictReader(io.StringIO((root/LIST).read_text(encoding='utf8'))))
    paths = {r['release_path'] for r in rows}
    check(len(rows)==len(paths) and REF in paths and RELEASE+'/run_maryland.py' in paths,
          'Bad allowlist or missing replay tools')
    check(sum(p.startswith('q1/bridge_md/seed/') for p in paths)==40,'Wrong seed count')
    for row in rows:
        p = row['source_path' if worktree else 'release_path']
        data = safe(root, p).read_bytes()
        check(len(data)==int(row['bytes']) and digest(data)==row['sha256'],
              'Input hash mismatch: '+p)
    return rows


def stage(dst, worktree):
    # Refuse a directory even if empty. No merging with an old calculation.
    check(not os.path.lexists(dst),'--out must be a new path')
    rows = allowlist(SOURCE, worktree)
    dst.mkdir(parents=True, exist_ok=False)
    dst = dst.resolve()
    for row in rows:
        p = row['source_path' if worktree else 'release_path']
        write(safe(dst,row['release_path']), safe(SOURCE,p).read_bytes())
    write(dst/LIST,(SOURCE/LIST).read_bytes())
    check(allowlist(dst)==rows, 'Staged allowlist mismatch')
    check(sum(p.is_file() for p in dst.rglob('*'))==len(rows)+1, 'Unexpected staged file')
    print('Reopened',len(rows),'sealed inputs plus allowlist; no prior q1 fit outputs.',flush=True)
    return dst


def fingerprint(root, name):
    data = safe(root, name).read_bytes()
    if not name.endswith('.csv'):
        # Numerical archives are byte checked. Text checks only normalise CRLF.
        if name.endswith('.json'):
            json.loads(data)
            data = data.replace(b'\r\n',b'\n')
        return {'sha256':digest(data)}
    drop = NOISE.get(name,())
    rows = csv.reader(io.StringIO(data.decode('utf-8-sig'),newline=''))
    head = next(rows)
    check(len(head)==len(set(head)) and set(drop)<=set(head), 'Bad CSV header: '+name)
    use = [i for i,k in enumerate(head) if k not in drop]
    # Keep every identifier, categorical value and numeric spelling, in order.
    sink = io.StringIO(newline='')
    out = csv.writer(sink, lineterminator='\n')
    out.writerow([head[i] for i in use])
    count = nvals = 0
    for row in rows:
        check(len(row)==len(head),'Ragged row: '+name)
        values = [row[i] for i in use]
        out.writerow(values)
        count += 1
        for item in values:
            try:
                nvals += int(math.isfinite(float(item)))
            except ValueError:
                pass
    result = {'rows':count, 'compared_columns':len(use), 'finite_cells':nvals,
              'csv_sha256':digest(sink.getvalue().encode())}
    if not drop:
        result['sha256_lf'] = digest(data.replace(b'\r\n',b'\n'))
    else:
        result['ignored_telemetry'] = list(drop)
    return result


def compare(root):
    refs = json.loads((root/REF).read_bytes())
    summary = {}
    mismatches = []
    for name, expected in refs.items():
        actual = fingerprint(root,name)
        if actual!=expected:
            mismatches.append(name)
        label = 'location' if name.startswith('q1/coverage/location/') else name.split('/')[1]
        group = summary.setdefault(label,dict(csv=0,json=0,npz=0,rows=0,finite_cells=0))
        group[name.rsplit('.',1)[1]] += 1
        for key in ('rows','finite_cells'):
            group[key] += actual.get(key,0)
    check(not mismatches,'Mismatched outputs: '+', '.join(mismatches))
    return dict(matched=len(refs), groups=summary, ignored_telemetry=NOISE,
                reference_sha256=digest((root/REF).read_bytes()))


def commands(workers):
    w = str(workers)
    return [
        ('.','q1/bridge_md/rebuild.py --out ert_stage2 --report reconstruction.json'),
        ('q1/challenge','maryland.py --workers '+w),
        ('q1/baselines','run.py'),
        ('q1/baselines','export_physical.py'),
        ('q1/baselines','check_api.py --save api_checks.json'),
        ('q1/baselines','spatial.py --workers '+w),
        ('q1/baselines','verify.py --save audit.json'),
        ('q1/coverage','freeze.py'),
        ('q1/coverage','run.py --workers '+w),
        ('q1/coverage','summarise.py'),
        ('q1/coverage','verify.py'),
        ('q1/coverage/si','audit.py'),
        ('q1/coverage/chronology','timeline.py --raw ../../../ert_stage2/data/raw'),
        ('q1/coverage/location','seal_inputs.py'),
        ('q1/coverage/location','fit_search.py --workers '+w),
        ('q1/coverage/location','score.py'),
        ('q1/coverage/location','audit_search.py'),
        ('q1/chemistry','chem_audit.py --raw ../../ert_stage2/data/raw --sanitized'),
        ('q1/chemistry','score_chemistry.py --distance-only --out distance'),
        ('q1/chemistry','contrast_bounds.py'),
        ('q1/chemistry','fit_intervals.py --out models'),
        ('q1/chemistry','compare_intervals.py --models models --out transfer --project'),
        ('q1/chemistry','compare_intervals.py --models models --out transfer --score'),
        ('q1/chemistry','validate_transfer.py --models models --out transfer'),
        ('q1/chemistry','check_all.py --sanitized'),
    ]


def verify(root):
    allowlist(SOURCE)
    check((root/LIST).read_bytes()==(SOURCE/LIST).read_bytes(), 'Input inventory differs')
    allowlist(root)
    # Re-check the rebuilt upstream tree after the last consumer has completed.
    with (root/'q1/bridge_md/inventory.csv').open(encoding='utf8',newline='') as stream:
        inv = list(csv.DictReader(stream))
    folder = (root/'ert_stage2').resolve()
    check(folder.parent==root and len(inv)==46,'Bad upstream root')
    for row in inv:
        f = (folder/row['path']).resolve()
        check(f.is_relative_to(folder) and digest(f.read_bytes())==row['release_sha256'],
              'Upstream replay hash mismatch: '+row['path'])
    return compare(root)


def replay(root,workers):
    env = os.environ.copy()
    for key in ('PYTHONPATH','PYTHONHOME','ERT_STUDY_ROOT'):
        env.pop(key,None)
    env.update({key:'1' for key in THREADS})
    env.update(PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1')
    started = time.perf_counter()
    report = dict(offline=True,workers=workers,blas_threads=1,
                  platform=platform.system()+' '+platform.machine(),
                  python=platform.python_version(),
                  packages={k:version(k) for k in ('numpy','scipy','openpyxl')},
                  allowlist_sha256=digest((root/LIST).read_bytes()),steps=[])
    tasks = commands(workers)
    with (root/'steps.jsonl').open('x',encoding='utf8',newline='\n') as log:
        for i,(folder,command) in enumerate(tasks,1):
            print(f'[{i}/{len(tasks)}] {folder}: python -B {command}',flush=True)
            then = time.perf_counter()
            proc = subprocess.run([sys.executable,'-B',*command.split()],cwd=root/folder,env=env)
            row = dict(cwd=folder,command='python -B '+command,
                       seconds=round(time.perf_counter()-then,3),exit=proc.returncode)
            report['steps'].append(row)
            print(json.dumps(row),file=log,flush=True)
            check(proc.returncode==0, 'Step failed; inspect steps.jsonl: '+command)
    report['comparisons'] = verify(root)
    report['elapsed_seconds'] = round(time.perf_counter()-started,3)
    write(root/'Maryland.json', encode(report))
    print('PASS:',report['comparisons']['matched'],'outputs,',report['elapsed_seconds'],'seconds.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out',type=Path,metavar='NEW',help='New independent directory')
    mode.add_argument('--verify',type=Path,metavar='EXISTING',help='Check existing replay without refitting')
    parser.add_argument('--workers',type=int,choices=(1,2),default=2)
    parser.add_argument('--stage-only',action='store_true',help='Prepare portable inputs; do not fit')
    parser.add_argument('--worktree',action='store_true',help='Maintainer: take the four overlay files from their authoring paths')
    args = parser.parse_args()
    if args.verify is not None:
        check(not (args.stage_only or args.worktree),'--verify reads only the distribution layout')
        print(json.dumps(verify(args.verify.resolve()),indent=2))
    else:
        check(not args.worktree or args.stage_only,'Use --worktree only when preparing a distribution')
        root = stage(args.out,args.worktree)
        if not args.stage_only:
            replay(root,args.workers)

