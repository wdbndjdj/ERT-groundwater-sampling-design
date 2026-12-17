"""Offline companion to the completed core replay. See README.md for inputs."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import time
from fractions import Fraction as Q
from statistics import mean

ROOT = Path(__file__).resolve().parent
CORE = '1a7413744f5a15528e59f882259bc15b90b5096420f04faecf7f609021876cdb'
WHEEL = 'ea762c3d29f4cca48d82df517b6d89fbce4db3107f9d78713e48cd321d5c9aa9'
MD = 'maryland/Maryland_control'
SPECS = {'chronology2':('delay.csv',23), 'feedback':('summary.csv',15),
         'eligibility':('summary.csv',80), MD:('summary.csv',14), 'qc_refit':('summary.csv',8)}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream, strict=True))


def save(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf8',newline='\n')


def hashes(root,index):
    seen = set()
    for line in index.read_text('utf8').splitlines():
        h,n = line.split('  ',1)
        p = PurePosixPath(n)
        require(p.parts and not p.is_absolute() and '..' not in p.parts and p.as_posix()==n
                and ':' not in n and '\\' not in n and n not in seen and re.fullmatch('[0-9a-f]{64}',h), 'bad path '+n)
        f = root/n
        require(f.is_file() and not f.is_symlink() and f.resolve().is_relative_to(root), 'absent or linked '+n)
        require(digest(f)==h, 'SHA-256 mismatch '+n)
        seen.add(n)
    return seen


def verify():
    require(__debug__ and not os.getenv('PYTHONOPTIMIZE'), 'Use Python with assertions enabled')
    man = ROOT/'MANIFEST.sha256'
    listed = hashes(ROOT,man)
    actual = {f.relative_to(ROOT).as_posix() for f in ROOT.rglob('*') if f.is_file() and f!=man and
              '__pycache__' not in f.parts and f.name not in ('.DS_Store','Thumbs.db')}
    require(listed==actual, 'unexpected or missing files '+str(sorted(listed^actual)))
    for name in listed:
        if name.endswith('.py'):
            compile((ROOT/name).read_bytes(),name,'exec')
    for section,(_,count) in SPECS.items():
        rows = read(ROOT/'reference'/(Path(section).name+'.csv'))
        require(len(rows)==count and all(None not in r and None not in r.values() for r in rows),section)
    print('PASS package',len(listed),'indexed files, 140 aggregate rows. MANIFEST.sha256',digest(man),flush=True)
    return digest(man)


def sources(a):
    study = a.study.resolve()
    if study.name.lower()=='q1' and (study/'sampling').is_dir():
        study = study.parent
    if (study/'study/q1').is_dir():
        study = study/'study'
    release = a.release.resolve()
    wheel = a.wheel.resolve()
    require(digest(wheel)==WHEEL,'unexpected xlrd wheel')
    require(digest(release/'MANIFEST.sha256')==CORE,'unexpected core release')
    require(len(hashes(release,release/'MANIFEST.sha256'))==590,'core member count')
    selected = hashes(study,ROOT/'study_inputs.sha256')
    require('q1/external_na/raw/MLSdata2002.xls' in selected and 'q1/challenge/full/folds.csv' in selected, 'study inputs')
    print('PASS core release,',len(selected),'study inputs and xlrd wheel',flush=True)
    return study,release,wheel


def compare(out):
    counts = {}
    for section,(name,count) in SPECS.items():
        expected = read(ROOT/'reference'/(Path(section).name+'.csv'))
        actual = read(out/section/name)
        require(len(actual)==len(expected)==count,'row count '+section)
        for i,(x,y) in enumerate(zip(expected,actual,strict=True),1):
            for k,v in x.items():
                w = y[k]
                if v==w:
                    continue
                approx = (section==MD and (k=='K' or k.startswith(('F','gain')))) or (section=='qc_refit' and k in ('mean_mdae','shortfall'))
                require(approx and math.isclose(float(w),float(v),rel_tol=1e-10,abs_tol=1e-10),f'{section} row {i}, field {k}, expected {v}, got {w}')
        counts[section]=count
    return counts


def qc(out):
    folder = out/'qc_refit'
    info = json.loads((folder/'audit.json').read_bytes())
    require([info[k] for k in ['surveys','decisions','shared_mask','nfold','nrefit']]==[30,15,2620,1440,240], 'QC fit counts')
    require(info['max_relative_gradient']<1e-8 and info['max_deviation_from_original']<1e-9,'QC fit diagnostics')
    for src in [info['computed'],json.loads((folder/'electrical.json').read_bytes())]:
        for k,h in src.items():
            require(k in {'actions.csv','profiles.csv','folds.csv','daily.csv','summary.csv','eligibility.csv'} and digest(folder/k)==h,'QC digest '+k)
    daily,acts = read(folder/'daily.csv'),read(folder/'actions.csv')
    require(len(daily)==len(acts)==120,'QC daily panel')
    for row in read(folder/'summary.csv'):
        def selected(records):
            return [r for r in records if (r['model'],r['rule'])==(row['model'],row['rule'])]
        d,a = selected(daily),selected(acts)
        require(len({r['date'] for r in d})==len(d)==len(a)==15, 'QC date coverage')
        require(mean(Q(r['shortfall']) for r in d)==Q(row['shortfall_exact']), 'QC exact shortfall')
        require(sum(int(r['changed']) for r in d)==int(row['changed']), 'QC choices')
        require(abs(mean(float(r['mdae']) for r in a)-float(row['mean_mdae']))<1e-10, 'QC error')
    print('PASS QC 1440 fold fits, 240 full fits, 120 daily records',flush=True)


def output_hashes(out):
    return {p.relative_to(out).as_posix():digest(p) for p in sorted(out.rglob('*')) if p.is_file() and p!=out/'COMPLETE.json'}


def check_saved(out, manifest):
    receipt = json.loads((out/'COMPLETE.json').read_bytes())
    require(receipt['addon_manifest']==manifest and receipt['core_manifest']==CORE,'run identity')
    require(receipt['output_sha256']==output_hashes(out),'output file inventory or hashes changed')
    require(receipt['aggregate_rows']==compare(out),'aggregate checks')
    require(len(receipt['steps'])==9 and all(step['exit_code']==0 for step in receipt['steps']),'step ledger')
    qc(out)
    print('PASS saved run, 5 analyses and 140 aggregate rows',flush=True)


def run(a,manifest):
    study,release,wheel = sources(a)
    out = a.out.resolve()
    require(not out.exists() and all(not out.is_relative_to(p) for p in (ROOT,study,release)),
            'Choose a new private --out outside the extracted package, study and release')
    q = study/'q1'
    out.mkdir(parents=True,exist_ok=False)
    logs = out/'logs'
    logs.mkdir()
    env = dict(os.environ,PYTHONDONTWRITEBYTECODE='1')
    for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
        env[key]='1'
    steps = []
    def step(label,script,*args):
        t = time.monotonic()
        print('RUN',label,flush=True)
        with (logs/(label+'.stdout')).open('xb') as stdout, (logs/(label+'.stderr')).open('xb') as stderr:
            proc = subprocess.run([sys.executable,'-B','-X','utf8',str(ROOT/script),*map(str,args)],
                                  cwd=ROOT,stdout=stdout,stderr=stderr,env=env)
        row = dict(step=label,script=script,exit_code=proc.returncode,seconds=round(time.monotonic()-t,3))
        steps.append(row)
        with (out/'steps.jsonl').open('a',encoding='utf8',newline='\n') as f:
            f.write(json.dumps(row)+'\n')
        require(proc.returncode==0,'failed '+label+' see logs/'+label+'.stderr')
        print('PASS',label,row['seconds'],'seconds',flush=True)
    water = ['--workbook',q/'external_na/raw/MLSdata2002.xls','--surveys',q/'external_na/derived/surveys.csv',
             '--roster',q/'sampling/depth/profiles.csv','--wheel',wheel]
    step('chronology','chronology2/latency.py',*water,'--output',out/'chronology2')
    step('chronology_check','timing_check.py',out/'chronology2')
    step('feedback','feedback/feedback.py',*water,'--experiment',q/'external_na/derived/experiment.json','--output',out/'feedback')
    step('feedback_check','timing_check.py',out/'feedback')
    step('eligibility','eligibility/eligibility.py','--q1',q,'--out',out/'eligibility')
    step('eligibility_check','eligibility/verify.py','--q1',q,'--out',out/'eligibility')
    step('qc_refit','qc_refit/refit.py','--q1',q,'--out',out/'qc_refit')
    qc(out)
    step('maryland',MD+'/run.py','--release',study,'--cache','--out',out/MD)
    step('maryland_check',MD+'/verify.py',out/MD,'--study',study)
    counts=compare(out)
    sources(a)
    require(verify()==manifest,'package changed')
    import numpy, scipy
    save(out/'COMPLETE.json',dict(addon_manifest=manifest,core_manifest=CORE,reader_sha256=WHEEL,
         versions=dict(python=sys.version.split()[0],numpy=numpy.__version__,scipy=scipy.__version__,xlrd='2.0.2'),
         steps=steps,aggregate_rows=counts,output_sha256=output_hashes(out)))
    check_saved(out,manifest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='mode',required=True)
    sub.add_parser('verify',help='Check this extracted package without data or fitting')
    r = sub.add_parser('run',help='Recompute the five studies from a completed core replay')
    for name in ['study','release','wheel','out']:
        r.add_argument('--'+name,type=Path,required=True)
    sub.add_parser('check',help='Recheck a completed private run').add_argument('--out',type=Path,required=True)
    args = parser.parse_args()
    manifest = verify()
    if args.mode=='run':
        run(args,manifest)
    elif args.mode=='check':
        check_saved(args.out.resolve(),manifest)


if __name__=='__main__':
    main()
