"""Replay the Farum field study offline in a fresh q1/ alongside ert_stage2/.

From q1/: python -B farum_test/run_farum.py --in-place --workers 2
Or use --out NEW to leave all inputs and pre-existing results untouched.
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from time import perf_counter
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1]
ALLOW = 'q1/farum_test/allowlist.csv'
REF = 'q1/farum_test/reference.json'
DATA = 'q1/external_eu/farum'
AUDIT = 'q1/audit_farum'
FIELD = 'q1/farum_test'
THREADS = ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS',
           'NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS','VECLIB_MAXIMUM_THREADS')


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(b):
    return sha256(b).hexdigest()


def encoded(d):
    return (json.dumps(d,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode()


def write(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('xb') as stream:
        stream.write(data)
    require(path.read_bytes()==data,'Failed write: '+path.name)


def local(root,name):
    p = Path(name)
    require(name.startswith(('q1/','ert_stage2/')) and p.as_posix()==name and
            not p.is_absolute() and '..' not in p.parts and ':' not in name and '\\' not in name,
            'Invalid manifest path')
    file = root/p
    require(file.resolve().is_relative_to(root) and not file.is_symlink(),
            'Input or result outside replay directory: '+name)
    return file


def inputs(root):
    with (root/ALLOW).open(encoding='utf8',newline='') as f:
        rows = list(csv.DictReader(f))
    named = {r['release_path'] for r in rows}
    require(len(rows)==len(named) and REF in named and FIELD+'/run_farum.py' in named,
            'Invalid release inventory')
    require(sum(x.startswith('ert_stage2/') for x in named)==6,'Study support inventory')
    for r in rows:
        name = r['release_path']
        p = local(root,name)
        require(p.is_file() and p.stat().st_size==int(r['bytes']) and digest(p.read_bytes())==r['sha256'],
                'Changed or missing release input: '+name)
    data = root/DATA
    meta = json.loads((data/'source_rights.json').read_bytes())
    require(meta['zenodo']['doi']==meta['datacite']['doi']=='10.5281/zenodo.7014792' and
            meta['zenodo']['rights']['id']==meta['datacite']['rightsList'][0]['rightsIdentifier']=='cc-by-4.0',
            'Wrong version or source license')
    require(meta['crossref']['doi']=='10.1029/2022WR032218' and
            any(item['URL'].endswith('creativecommons.org/licenses/by/4.0/') for item in meta['crossref']['license']),
            'Wrong marker source')
    with (data/'inputs.csv').open(encoding='utf8',newline='') as f:
        tx2 = list(csv.DictReader(f))
    with ZipFile(data/'selected_tx2.zip') as z:
        names = {r['member'] for r in tx2}
        require(len(tx2)==len(names)==len(z.namelist())==21 and names==set(z.namelist()),
                'Unexpected archive inventory')
        for r in tx2:
            name = r['member']
            require(name.lower().endswith('.tx2') and z.getinfo(name).file_size==int(r['bytes'])
                    and digest(z.read(name))==r['sha256'],'Changed TX2 input: '+name)
    return rows


def copy_to(out):
    require(not os.path.lexists(out),'Use --out with a new directory')
    rows = inputs(SOURCE)
    out.mkdir(parents=True,exist_ok=False)
    out = out.resolve()
    for r in rows:
        name = r['release_path']
        write(local(out,name),local(SOURCE,name).read_bytes())
    write(out/ALLOW,(SOURCE/ALLOW).read_bytes())
    require(inputs(out)==rows,'Copy verification failed')
    return out


def fingerprint(path):
    data = path.read_bytes()
    ans = {'bytes':len(data),'sha256':digest(data)}
    if path.suffix=='.csv':
        with path.open(encoding='utf-8-sig',newline='') as f:
            lines = csv.reader(f)
            n = len(next(lines))
            length = 0
            for row in lines:
                require(len(row)==n,'Nonrectangular table '+path.name)
                length+=1
        ans.update(rows=length,columns=n)
    elif path.suffix=='.json':
        json.loads(data)
    elif path.suffix=='.npz':
        with ZipFile(path) as z:
            require(z.testzip() is None,'Corrupt array archive: '+path.name)
    return ans


def results(root):
    inputs(root)
    references = json.loads((root/REF).read_bytes())
    stats = {}
    diffs = []
    for name,wanted in references.items():
        p = local(root,name)
        if not p.is_file() or fingerprint(p)!=wanted:
            diffs.append(name)
        group = ('field_inputs' if name.startswith(DATA+'/') else 'independent_audit'
                 if name.startswith(AUDIT+'/') else 'forward' if '/operators/' in name else 'comparison')
        s = stats.setdefault(group,dict(csv=0,rows=0,json=0,npz=0))
        s[p.suffix[1:]] += 1
        s['rows'] += wanted.get('rows',0)
    require(not diffs,'Reference mismatch; check the numerical environment: '+', '.join(diffs))
    for name in ('Table_Farum.csv','Table_Farum_pairs.csv','Table_Farum_checks.csv'):
        require((root/AUDIT/'si'/name).read_bytes()==(root/AUDIT/'compact'/name).read_bytes(),
                'Supplementary table mismatch: '+name)
    return dict(files=len(references),groups=stats,reference_sha256=digest((root/REF).read_bytes()),
                verified_members=21,identical_si_tables=3)


def steps(workers):
    return [
        ('00',DATA,'verify.py'),
        ('01',DATA,'build.py'),
        ('01',DATA,'register.py'),
        ('01',DATA,'audit.py'),
        ('02',FIELD,'operator_field.py primary'),
        ('03',FIELD,'operator_field.py refined'),
        ('03',FIELD,'operator_field.py compare'),
        ('04',FIELD,'compare.py --workers '+str(workers)),
        ('05',AUDIT,'refit.py'),
        ('06',AUDIT,'reselect.py --workers '+str(workers)),
        ('07',AUDIT,'compact.py'),
        ('07',AUDIT,'reconcile.py'),
        ('07',AUDIT,'verify.py --bundle'),
    ]


def run(root,workers):
    started = perf_counter()
    inputs(root)
    # In-place mode is for a clean staging tree only. Do not merge with a
    # partially completed or archived run, including an empty fit directory.
    refs = json.loads((root/REF).read_bytes())
    protected = list(refs)+[FIELD+'/'+key for key in ('operators','results','replay')]+[
        AUDIT+'/'+key for key in ('nested','tables','compact')]
    for name in protected:
        require(not os.path.lexists(local(root,name)), 'Existing output: '+name+'; use --out NEW')
    work = root/FIELD/'replay'
    work.mkdir(exist_ok=False)
    env = os.environ.copy()
    for key in ('PYTHONPATH','PYTHONHOME','ERT_STUDY_ROOT'):
        env.pop(key,None)
    env.update({k:'1' for k in THREADS})
    env.update(PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1')
    ledger = []
    with (work/'steps.jsonl').open('x',encoding='utf8',newline='\n') as log:
        for tag,folder,cmd in steps(workers):
            print(f'[{tag}] {folder}: python -B {cmd}',flush=True)
            start = perf_counter()
            call = subprocess.run([sys.executable,'-B',*cmd.split()],cwd=root/folder,env=env)
            row = dict(stage=tag,cwd=folder,command='python -B '+cmd,exit=call.returncode,
                       seconds=round(perf_counter()-start,3))
            print(json.dumps(row),file=log,flush=True)
            ledger.append(row)
            require(call.returncode==0,'Step failed: '+cmd+'; see farum_test/replay/steps.jsonl')
    checks = results(root)
    summary = dict(checks=checks,offline=True,workers=workers,blas_threads=1,
                   python=platform.python_version(),platform=platform.system()+' '+platform.machine(),
                   numpy=version('numpy'),scipy=version('scipy'),steps=ledger,
                   allowlist_sha256=digest((root/ALLOW).read_bytes()),
                   elapsed_seconds=round(perf_counter()-started,3))
    write(work/'Farum.json',encoded(summary))
    print('PASS:',checks['files'],'outputs; 21 TX2 members; 3 SI tables;',
          summary['elapsed_seconds'],'seconds.')


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument('--in-place',action='store_true',help='Fresh release workspace only')
    mode.add_argument('--out',type=Path,metavar='NEW',help='Build a fresh independent replay in NEW')
    mode.add_argument('--verify',action='store_true',help='Reopen expected outputs here without fitting')
    mode.add_argument('--check-inputs',action='store_true',help='Only verify release inputs and archive bodies')
    ap.add_argument('--workers',type=int,choices=(1,2),default=2)
    args = ap.parse_args()
    if args.verify:
        print(json.dumps(results(SOURCE),indent=2))
    elif args.check_inputs:
        print('Verified',len(inputs(SOURCE)),'sealed files, plus allowlist; 21 exact TX2 inputs.')
    else:
        run(SOURCE if args.in_place else copy_to(args.out),args.workers)

