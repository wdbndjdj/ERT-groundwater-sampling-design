"""Single-process geometry supplement. Run only after the upstream study stages."""
import argparse, csv, hashlib, json, os, subprocess, sys, time
from pathlib import Path
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[var]='1'
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
G=HERE.parent
Q=G.parent
STAGES=('md','cape','anomaly')

def inputs(stage):
    study=Q.parent/'ert_stage2'
    use=[study/name for name in ('dc3d.py','ertstudy.py','wet_controls.py','run_field.py',
        'configs/study.json','configs/inversion.json')]
    if stage=='md':
        use.extend(study/name for name in ('specificity.py','nuisance_check.py','configs/specificity.json',
            'configs/nuisance.json','identifiability/basis.csv','data/derived/electrodes.csv',
            'data/derived/observations.csv','split_audit/pair_folds.csv','split_audit/rows.csv'))
        jobs=Q/'challenge/full'
        use.extend(jobs/(s+'.csv') for s in ('predictions','means','choices','support'))
        ep=json.loads((study/'configs/study.json').read_text(encoding='utf8'))['bracketed']
        for mode,epochs in (('endpoints',(3,9)),('intersection',ep)):
            use.extend(jobs/f'{mode}_t{e:02d}_f{k}.npz' for e in epochs for k in range(1,6))
        return use
    use.extend(Q/name for name in ('cape/operator_cape.py','cape/cape_data.py','cape/transfer.py',
        'challenge/common.py','physics/spectral.py','physics/buried.py','cape/operators/primary.npz'))
    use.extend(Q/'external_na/derived'/(s+'.csv') for s in ('electrodes','geometry','resistance','surveys'))
    runs=Q/'cape/runs/fixed_primary_1.25_nested'
    for k in ((1,6) if stage=='cape' else (1,)):
        folds=sorted(runs.glob(f'*_f{k}.npz'))
        if len(folds)!=33:raise FileNotFoundError(f'Expected 33 files ending in _f{k}.npz under {runs}')
        use.extend(folds)
    if stage=='cape':
        use.extend(Q/n for n in ('external_na/sources.bib','venue/nearest.bib','protocols/02_cape.md',
            'protocols/03_orbits.md','cape/orbits/fixed_primary_1.25_nested/mirror.csv',
            'cape/orbits/fixed_primary_1.25_nested/checks.json'))
    else:
        use.extend(Q/n for n in ('decision/probe.py','protocols/05_probe.md','protocols/06_nonlinear.md'))
        use.extend(Q/'decision/field'/(n+'.csv') for n in ('geometry','scores','phases','splits'))
        for grid in ('coarse','fine'):
            use.extend([Q/'decision/sources'/grid/'outcomes.npz',Q/'decision/simulation'/grid/'ideal.csv'])
        use.extend(Q/'decision/sources/fine'/(n+'.npz') for n in ('unit','I_weak','I_strong','P_weak','P_strong'))
    return use

def hashfile(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def manifest(stages):
    external=sorted({p for stage in stages for p in inputs(stage)})
    files=[Q/p for p in (HERE/'sources.txt').read_text(encoding='utf8').splitlines()]
    missing=[str(p) for p in files+external if not p.is_file()]
    if missing:raise FileNotFoundError('Missing dependencies:\n'+'\n'.join(missing))
    return {p.relative_to(Q.parent).as_posix():hashfile(p) for p in external+files}

def maryland():
    # Same endpoint recovery, without the older nuisance/decoys archive or old
    # release's verification inputs. The full nested outputs are the reference.
    sys.path.insert(0,str(G))
    import recover as r
    import numpy as np
    assert r.ROOT==Q.parent/'ert_stage2'
    assert r.PARAMS['joint_decoy']==dict(mask='endpoints',split='purged',block='inc_1.2',n_translations=728)
    r.PRED.mkdir(exist_ok=True)
    p=r.load_pairs();l=r.linear(p)
    np.savez_compressed(r.PRED/'design.npz',keys=p.keys,abmn=p.abmn+1,xy=p.xy,ok=l.ok,geometric=p.good_g,
        S=l.S,source=r.shapes(r.CENTRE)[:,0],alternatives=r.shapes(r.ALT),xyz=r.ALT,centre=r.CENTRE,
        strict_fold=p.folds['strict_fold'],row_number=p.rid[3])
    r.setup(p,l)
    outputs=[r.job((e,k)) for e in (3,9) for k in range(1,6)]
    assert sum(j['n_test'] for j in outputs)==3879
    r.rows(r.PRED/'manifest.csv',outputs)

def sequence(stage,tex=False):
    if stage=='md':
        yield ('release/run.py','_md_endpoint')
        yield ('challenge_bounds.py',)
        yield ('shallow.py',)
        yield ('shallow.py','--field')
    elif stage=='cape':
        yield ('reflection_theory/check_reflection.py',)
        yield ('cape_perturb/run.py',)
        yield ('cape_perturb/verify.py',)
        yield ('reflection_theory/audit.py',*(['--tex'] if tex else []))
    elif stage=='anomaly':
        yield ('anomaly/utility.py',)
        for grid in ('coarse','fine_panel','fine'):yield ('anomaly/design.py',grid)
        yield ('anomaly/replay.py',)
        yield ('anomaly/audit.py',*(['--tex'] if tex else []))
    else:raise ValueError(stage)

def run(stages,args):
    from aggregate import check
    before=manifest(stages)
    local=HERE/'observed'
    local.mkdir(exist_ok=True)
    ledger=dict(inputs=before,stages={})
    for stage in stages:
        commands=[]
        if not args.check_only:
            for task in sequence(stage,args.tex):
                cmd=[sys.executable,'-B','-X','utf8',str(G/task[0]),*task[1:]]
                print('Running:',*task,flush=True)
                mark=time.monotonic()
                p=subprocess.run(cmd,cwd=G,capture_output=True,text=True,encoding='utf8')
                if p.returncode!=0:
                    print(p.stdout[-1800:],p.stderr[-2600:],file=sys.stderr,flush=True)
                    raise SystemExit(p.returncode)
                commands.append(dict(script=list(task),exit=p.returncode,seconds=round(time.monotonic()-mark,2)))
        stats=check(stage)
        ledger['stages'][stage]=dict(commands=commands,comparison=stats)
        print('Verified:',stage,stats,flush=True)
    assert before==manifest(stages),'Upstream/source file changed during run'
    (local/('audit_'+'_'.join(stages)+'.json')).write_text(json.dumps(ledger,indent=2)+'\n',encoding='utf8')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions are required. Do not run with -O.')
    os.environ['ERT_STUDY_ROOT']=str(Q.parent/'ert_stage2')
    os.environ['ERT_CHALLENGE_ROOT']=str(Q/'challenge/full')
    if sys.argv[1:]==['_md_endpoint']:maryland();raise SystemExit
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['all',*STAGES],nargs='?',default='all')
    parser.add_argument('--check-only',action='store_true',help='Compare existing outputs only')
    parser.add_argument('--tex',action='store_true',help='Compile the optional article and SI extracts')
    parser.add_argument('--inputs',action='store_true',help='List external runtime prerequisites, without copying them')
    args=parser.parse_args()
    stages=STAGES if args.stage=='all' else (args.stage,)
    if args.inputs:
        for p in sorted({p for stage in stages for p in inputs(stage)}):print(p.relative_to(Q.parent).as_posix())
    else:run(stages,args)
