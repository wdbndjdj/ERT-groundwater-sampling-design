"""From resistivity to sampling: verify the archive, replay or compare a run.

  python -B reproduce.py verify
  python -B reproduce.py all --out NEW --download --workers 8
  python -B reproduce.py all --out NEW --cape-raw DIR --tank-cache DIR --rifle-raw FILE
  python -B reproduce.py check --out FINISHED

Keep NEW outside this package. Read DATA_AND_RIGHTS.md first. Network access
is opt-in. The reference fits use the pinned Windows CPython environment.
"""
from pathlib import Path,PurePosixPath
from concurrent.futures import ThreadPoolExecutor,wait,FIRST_COMPLETED
import argparse,csv,hashlib,json,math,os,platform,shutil,subprocess,sys,time,threading
from importlib.metadata import version

ROOT=Path(__file__).resolve().parent
MAN=ROOT/'MANIFEST.sha256'
REF=ROOT/'reference'
PY=sys.executable
RIFLE_SHA='ca845843cc2e30001eddfc3141aa9dc5ee330ca56ab4ff4fb2d8427f61537aa2'
MD='q1/bridge_md/release/run_maryland.py'
MUTEX=threading.Lock()
def require(value,message):
    if not value:raise RuntimeError(message)
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def near(a,b):
    return math.isclose(float(a),float(b),rel_tol=2.e-8,abs_tol=2.e-8)
def one(data,**where):
    hits=[r for r in data if all(r[k]==str(v) for k,v in where.items())]
    require(len(hits)==1,'Expected one match: '+str(where))
    return hits[0]
def reference(folder):
    field=read(folder/'publication_data/field_comparison.csv')
    require(len(field)==13,'Field comparison incomplete')
    for r in field:
        for key in ('mdae','mae','p90'):
            B,K,F=(float(r[m+'_'+key]) for m in 'BKF')
            eq=[100*(B-F)/B,100*(F-K)/B,100*(B-K)/B,100*(F-K)/F]
            for val,prefix in zip(eq,('local','added','total','relative_F'),strict=True):
                require(near(val,r[prefix+'_'+key]),'Bad risk partition '+r['period'])
    checks=[('t03',40.4027535011,10.5136576452),('t04',54.0030186857,13.5941750816),
            ('near',9.9273451264,-2.6016318828),('late',-6.6359293321,3.5184375094),
            ('F1',-.93540162398,-.335274031),('F2',-.3753963163,-.020805280)]
    for when,b,f in checks:
        row=one(field,period=when)
        require(near(row['total_mdae'],b) and near(row['relative_F_mdae'],f),'Bad field reference: '+when)
    f=folder/'sampling'/'water_score'
    frontier=read(f/'frontier_summary.csv');totals=read(f/'summary.csv')
    for r in frontier:
        require(near(float(r['floor'])+float(r['selection']),r['regret']),'Water decomposition')
        require(near(float(r['utility'])+float(r['regret']),r['oracle']),'Water closure')
    for name,expected in (('K',76.3444444444),('B',76.3444444444),('Z',45.5666666667),('ZK',45.4777777778)):
        r=one(frontier,variant='primary',model=name)
        require(near(r['regret'],expected) and int(r['n'])==15,'Water result: '+name)
    require(near(one(totals,variant='primary',model='persistence')['regret'],31.9333333333),'Profile control')
    z=one(read(f/'alignment.csv'),variant='primary',model='Z')
    require(int(z['n_changed_outcomes'])==0 and near(z['repeat_first'],z['actual']),'Constant alternative')
    signs=read(f/'signs.csv')
    require([int(one(signs,variant='primary',family=j)['count']) for j in ('one','two')]==[3,11],'Action catalogue')
    win=one(read(folder/'geometry/port_review/sensitivity.csv'),variant='primary')
    require([int(win[k]) for k in ('wins','ties','losses')]==[5,6,4],'Day counts')
    opp=one(read(folder/'geometry/port_review/phase_diagnostic.csv'),phase='all')
    require(int(opp['opposite_strict'])==5,'Electrical-water comparison')
    bounds=read(folder/'sampling/completions/bounds.csv')
    for rule in ('fixed','daily'):
        r=one(bounds,rule=rule,deviation=0)
        require(near(r['lower'],63.65) and near(r['uniform'],76.344444444444),'Balanced pair minimum')
    gap=one(read(folder/'geometry/policy_gap/summary.csv'),comparison='Z-upper',k=2,width_m='all',readout='shared')
    require([int(gap[j]) for j in ('same_law','n')]==[72,90] and gap['sharp_abs_mean']=='1/5','Shared profile bound')
    support=read(folder/'sampling/resolution/scores.csv')
    for w,loss in zip([4,2,1],[76.34,143.26,144.85],strict=True):
        r=one(support,width=w,readout='block',model='K',k=2,precision=8)
        require(round(float(r['regret']),2)==loss,'Depth support')
    tank=read(folder/'external_candidates/tank_eval/reproduced/summary.csv')
    for rule,v in [('K',6.375347222222),('F',7.54212962963),('repeat_K',11.10150462963),('repeat_F',6.78449074074),('lower',.31666666667)]:
        r=one(tank,panel='primary',weighting='transition',phase='all',rule=rule)
        require([int(r[k]) for k in ('transitions','electrical_bins','well_transitions')]==[24,14,144] and near(r['shortfall'],v),'Tank panel')
    rifle=read(folder/'audit_sampling/rifle_check/reproduced/scores.csv')
    r=one(rifle,case='primary',well='equal_wells',method='own_two')
    require(near(r['loss'],.023675651095) and [int(r[k+'_dates_vs_upper']) for k in ('win','tie','loss')]==[13,15,40],'Rifle own-pair policy')
    fraction=read(folder/'audit_sampling/boundary_review/reproduced/summary.csv')
    require(len(fraction)==19,'Fractional sensitivity')
    for width in [4,2,1]:
        for mode in ('point','block'):
            k,z,u=[one(fraction,width_m=width,readout=mode,model=t) for t in ('K','Z','upper')]
            require(float(k['mean_shortfall_uS_cm'])>float(z['mean_shortfall_uS_cm'])==float(u['mean_shortfall_uS_cm']) and
                    float(k['mean_fraction_missed'])<float(z['mean_fraction_missed'])==float(u['mean_fraction_missed']),'Objective reversal')
    gaps=read(folder/'thresholds/reproduced/summary.csv')
    require(len(gaps)==60 and sum(float(r['D'])>0 for r in gaps)==11,'Threshold panels')
    for name,fixed,rule,expected in [
            ('cape_4_block','common','Z','0'),('cape_4_block','common','ZK','4/1215'),
            ('cape_4_block','common','smooth','1/210'),('cape_4_block','common','persistence','1/6'),
            ('tank','common','K','0'),('tank','by_well','F','1/216'),('rifle','by_well','own_two','4001453/389136384')]:
        require(one(gaps,panel=name,fixed=fixed,policy=rule)['exact_D']==expected,'Threshold solution')
    stable=read(folder/'thresholds/calendar/summary.csv')
    require(len(stable)==30,'Calendar table')
    for rule in ('ZK','smooth'):
        require(all(r['exact_D']=='0' for r in stable if r['policy']==rule and int(r['budget'])>0),'Fragility')
    for fam,limit in [('any','3/88'),('run','1/22')]:
        require(one(stable,policy='persistence',family=fam,budget=4)['exact_D']==limit,'Calendar margin')
    print('PASS loss reweighting, 60 threshold and 30 calendar summaries.',flush=True)
    print('PASS balanced pairs, equal-action counts, support, laboratory and water-only controls.',flush=True)
    print('PASS 13 field summaries, 3 losses,',len(frontier),'water decompositions; K 76.34 vs Z 45.57; repeat-first check.',flush=True)
def verify():
    require(__debug__ and not os.getenv('PYTHONOPTIMIZE'),'Run with assertions enabled.')
    seen=set()
    for line in MAN.read_text(encoding='utf8').splitlines():
        h,rel=line.split('  ',1)
        p=PurePosixPath(rel)
        require(p.as_posix()==rel and '..' not in p.parts and not p.is_absolute() and ':' not in rel and '\\' not in rel,'Unsafe path')
        f=ROOT/p
        require(f.resolve().is_relative_to(ROOT) and not f.is_symlink() and f.is_file(),'Missing or linked: '+rel)
        require(rel not in seen and digest(f)==h,'Repeated path or changed file: '+rel)
        seen.add(rel)
    actual={p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*') if p.is_file() and
            '__pycache__' not in p.parts and '.git' not in p.parts and p!=MAN and p.name not in ('.DS_Store','Thumbs.db')}
    require(seen==actual,'Uninventoried or missing files: '+', '.join(sorted(seen^actual)))
    print('PASS',len(seen),'inventory entries; MANIFEST.sha256',digest(MAN),flush=True)
    reference(REF)
    for cmd in [['q1/decision_gpu/verify.py'],['tank_reproduction/run.py','verify']]:
        subprocess.run([PY,'-B','-X','utf8',*cmd],cwd=ROOT,check=True)
    print('PASS offline archive check. This is not a refit.',flush=True)
def compare(dst):
    q=dst/'q1';nfiles=nrows=ncells=equal=0;worst=0.
    for gold in sorted(REF.rglob('*.csv')):
        rel=gold.relative_to(REF)
        p=q/rel
        require(p.is_file(),'Missing output: '+str(rel))
        a,b=read(gold),read(p)
        require(len(a)==len(b) and len(a)>0,'Row count: '+str(rel))
        same=digest(gold)==digest(p)
        for i,(l,r) in enumerate(zip(a,b,strict=True),2):
            require(list(l)==list(r),'Columns: '+str(rel))
            for k,x in l.items():
                y=r[k]
                if x==y:continue
                try:
                    require(near(x,y),f'Difference at {rel}:{i}:{k} ({x} versus {y})')
                    worst=max(worst,abs(float(x)-float(y)))
                except (ValueError,TypeError):
                    raise RuntimeError(f'Non-numeric difference at {rel}:{i}:{k}: {x} versus {y}') from None
        nfiles+=1;nrows+=len(a);ncells+=len(a)*len(a[0]);equal+=int(same)
    reference(q)
    reftex=sorted((REF/'paper/parts').glob('table_*.tex'))
    require(len(reftex)==3 and all(p.read_bytes()==(q/p.relative_to(REF)).read_bytes() for p in reftex),'Typeset tables')
    figures={};matches=0
    for line in (REF/'figures.sha256').read_text(encoding='utf8').splitlines():
        expected,name=line.split('  ',1)
        file=q/name
        require(file.read_bytes().startswith(b'%PDF-') and file.stat().st_size>1000,'Missing figure '+name)
        figures[name]=digest(file);matches+=int(figures[name]==expected)
    require(len(figures)==7,'Figure count')
    for path in ('external_candidates/sampler/reproduced.json','external_candidates/sampler/local/rifle.tab'):
        data=q/path
        if path.endswith('.json'):
            require(json.loads(data.read_bytes())==json.loads((ROOT/'q1/external_candidates/sampler/rifle_reference.json').read_bytes()),'Rifle summary')
        else: require(digest(data)==RIFLE_SHA,'Rifle source')
    stats=dict(summary_files=nfiles,byte_identical=equal,rows=nrows,cells=ncells,max_absolute_difference=worst,typeset_tables=len(reftex),identical_main_figures=matches,figure_sha256=figures)
    print('PASS output tables',json.dumps(stats),flush=True)
    return stats
def settings():
    env=os.environ.copy()
    for k in ('PYTHONPATH','PYTHONHOME','ERT_STUDY_ROOT','ERT_CHALLENGE_ROOT'):env.pop(k,None)
    for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS'):env[k]='1'
    env.update(PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',PYTHONUNBUFFERED='1')
    return env
def write(f,data):
    with f.open('x',encoding='utf8',newline='\n') as stream:json.dump(data,stream,indent=2,allow_nan=False)
def prepare(opts):
    out=opts.out.resolve()
    require(not out.is_relative_to(ROOT) and not ROOT.is_relative_to(out),'Use a separate output path outside the release')
    if opts.download:
        require(not opts.cape_raw and not opts.tank_cache and not opts.rifle_raw,'Use --download alone or provide three input paths')
    else:
        require(opts.cape_raw and opts.tank_cache and opts.rifle_raw,'Supply --cape-raw + --tank-cache + --rifle-raw or explicitly opt into --download')
        require(opts.rifle_raw.is_file() and digest(opts.rifle_raw)==RIFLE_SHA,'Wrong Rifle input: use unmodified text export')
        for f in (opts.cape_raw,opts.tank_cache):require(f.is_dir(),'Missing local inputs: '+str(f))
    require(not out.exists() and not out.is_symlink(),'Use a NEW private directory')
    out.mkdir(parents=True)
    log=out/'logs';log.mkdir()
    spec=dict(manifest=digest(MAN),python=platform.python_version(),system=platform.system(),machine=platform.machine(),
        versions={k:version(k) for k in ('numpy','scipy','pandas','requests','openpyxl','matplotlib')},
        download=opts.download,workers=opts.workers,blas_threads=1)
    write(log/'environment.json',spec)
    print(spec,flush=True)
    return out,log
HEAD=('maryland','maryland_verify','cape_inputs','operators','eligibility')
def init_steps(jobs,out,download):
    work=out/'study'
    return [(HEAD[0],[MD,'--workers',min(2,jobs),'--out',work]),
            (HEAD[1],[MD,'--verify',work]),
            (HEAD[2],['external_na/rebuild.py']+(['--download'] if download else [])),
            (HEAD[3],['cape/operator_cape.py']),(HEAD[4],['cape/cape_data.py'])]
def make_plan(jobs,out,download,cache):
    queue={}
    def task(name,slots,depends,commands):
        assert name not in queue
        queue[name]=(min(slots,jobs),set(depends.split()),commands)
    def cap(n):return min(n,jobs)
    def once(name,w,deps,cmd):task(name,w,deps,[(name,cmd)])
    task('smooth',3,'',[('smooth',f'baselines/reproduce_cape.py --workers {cap(3)}')])
    for key,flags in [('main',''),('narrow','--sd 0.625'),('broad','--sd 2.5'),
            ('endpoint','--population endpoint'),('refined','--variant refined'),('water','--variant water')]:
        count=cap(3 if key=='main' else 2)
        task(key,count,'' if key=='main' else 'main',[
            ('transfer_'+key,f'cape/transfer.py --workers {count} '+flags),
            ('orbit_'+key,'cape/orbits.py '+flags)])
    task('farum',2,'',[('farum',f'farum_test/run_farum.py --in-place --workers {cap(2)}'),
                      ('farum_verify','farum_test/run_farum.py --verify')])
    task('nonlinear',1,'farum',[(k,'decision/nonlinear.py '+k) for k in ('coarse','fine','compare')])
    task('sims',3,'nonlinear',[(f'sim_{g}',f'decision/simulate.py {g} --workers {cap(3)}') for g in ('coarse','fine')])
    once('check_physics',1,'sims','audit_nonlinear/run.py --out reproduced')
    task('probes',1,'',[('probe','decision/probe.py')]+[('probe_'+s,'audit_cape/probe/'+s+'.py') for s in ('replay','compare','ties','render')])
    task('exact',1,'probes',[('exact','decision_gpu/run_cpu.py --out reproduced'),('exact_check','decision_gpu/verify.py --rerun decision_gpu/reproduced')])
    task('sampling',3,'',[('port_rank',f'sampling/rank.py --workers {cap(3)}')]+[
        ('port_'+k,'sampling/'+k+'.py') for k in ('score','depth','frontier','alignment')]+[
        ('port_check','audit_sampling/check_release.py'),('port_hull','venue/referee/decision/hull_check.py'),
        ('port_excel','audit_cape/water_sampling/check.py --production'),
        ('port_sensitivity','geometry/port_review/stress.py')])
    once('r5',2,'main',f'audit_cape/run_reciprocal.py --workers {cap(2)}')
    task('match',1,'main smooth',[('match','baselines/reproduce_cape.py --verify-only --with-location-check'),
                              ('smooth_table','baselines/si_smooth.py')])
    task('geometry',1,'probes sims main',[('geometry','geometry/release/run.py all'),
            ('extra','geometry/anomaly/selectors_extra.py'),('extra_audit','geometry/anomaly/audit_extra.py')])
    tank=out/'tank_private'
    task('tank',1,'farum',[('tank',[ROOT/'tank_reproduction/run.py','reproduce','--work',tank]+
         (['--download'] if download else ['--cache',cache])),
         ('tank_check',[ROOT/'tank_reproduction/run.py','verify','--work',tank])])
    once('md_recheck',1,'','bridge_md/si_read/verify_si.py --q1 .')
    task('rank_support',1,'sampling',[
        ('support_fit','sampling/resolution.py'),('support_score','sampling/score_resolution.py'),
        ('policy_gap','geometry/policy_gap/verify.py'),('quantize','sampling/quantization.py'),
        ('gap_independent','geometry/coarsening/support/check.py'),
        ('gap_prefix','geometry/coarsening/support/prefix.py'),('gap_compare','geometry/coarsening/support/compare.py')])
    task('tied',1,'sampling',[
        ('balance','sampling/completions.py'),('balance_proof','geometry/four_ports/verify.py'),
        ('balance_xls','audit_sampling/four_tie/check.py --q1 . --out audit_sampling/four_tie/results'),
        ('coarsening','geometry/coarsening/fixed.py')])
    task('feedback',1,'sampling',[
        ('budget','audit_sampling/budget/replay.py --q1 . --out audit_sampling/budget/results --compare'),
        ('endpoint_loss','audit_sampling/endpoint/replay.py --q1 . --out audit_sampling/endpoint/results'),
        ('drop_one','audit_sampling/endpoint/loss_check.py --q1 . --results audit_sampling/endpoint/results'),
        ('decision_art','audit_sampling/decision_viz/draw.py --rebuild audit_sampling --out audit_sampling/decision_viz/reproduced'),
        ('water_support','audit_cape/support_check/check.py --output audit_cape/support_check/reproduced')])
    task('layer_test',1,'',[
        ('layers','audit_nonlinear/ranking/layers.py --out reproduced'),
        ('layers_verify','audit_nonlinear/ranking/verify.py --results reproduced'),
        ('layers_table','audit_nonlinear/ranking/table.py --results reproduced')])
    task('units',1,'main farum tank',[
        ('unit_records','audit_sampling/units/verify.py --report-dir ../../unit_audit'),
        ('unit_grid','audit_sampling/units/mesh_join.py --report-dir ../../unit_audit')])
    tt=tank/'q1/external_lab/tank'
    dst='external_candidates/tank_eval/reproduced'
    task('tank_actions',1,'tank',[
         ('tank_actions',['external_candidates/tank_eval/replay.py','--tank',tt,'--out',dst,'--reference','external_candidates/tank_eval/reference']),
         ('tank_readback',['external_candidates/tank_eval/readback.py','--tank',tt,'--results',dst]),
         ('tank_independent',['baselines/portability/tank_replay/check_tank.py','--tank',tt])])
    task('rifle',1,'',[
         ('rifle','external_candidates/sampler/rifle_replay.py --check --out external_candidates/sampler/reproduced.json'+(' --download' if download else '')),
         ('rifle_check','audit_sampling/rifle_check/replay.py --input external_candidates/sampler/local/rifle.tab --out audit_sampling/rifle_check/reproduced')])
    once('nonlinear_art',1,'probes sims','audit_nonlinear/visual/figures.py')
    once('fraction',1,'rank_support','audit_sampling/boundary_review/fraction.py --out audit_sampling/boundary_review/reproduced')
    task('thresholds',1,'rank_support feedback tank_actions rifle',[
            ('thresholds','thresholds/envelope.py --out thresholds/reproduced'),
            ('threshold_check','thresholds/check.py --out thresholds/reproduced'),
            ('calendar','thresholds/robust.py --out thresholds/calendar'),
            ('calendar_check','thresholds/robust.py --verify thresholds/calendar')])
    task('art',1,'main farum thresholds',[('art','publish/figures.py'),('hydro','publish/hydro_figures.py'),
            ('hit_fig','publish/hit_figure.py'),('tables','publish/tables.py')])
    once('claims',1,'art match tied feedback','baselines/portability/claim_check/claims.py .')
    return queue
def command_for(cmd):
    return cmd.split() if isinstance(cmd,str) else list(map(str,cmd))
def portable(cmd,out,cache):
    def token(x):
        if cache and x==str(cache):return '@tank-cache'
        for tag,base in (('@run',out),('@package',ROOT)):
            if x==str(base):return tag
            if x.startswith(str(base)+os.sep):return tag+'/'+Path(x).relative_to(base).as_posix()
        return x
    return list(map(token,command_for(cmd)))
def verify_ledger(out,rows,spec,chains):
    jobs=spec['workers'];download=spec['download']
    require(type(jobs) is int and 1<=jobs<=18 and isinstance(download,bool),'Run parameters')
    cache=Path('@tank-cache')
    plan=make_plan(jobs,out,download,cache)
    require(chains==sorted(plan),'Incomplete dependency chains')
    expected=dict(init_steps(jobs,out,download))
    parents={}
    for name,(slots,deps,cmds) in plan.items():
        prev={plan[d][2][-1][0] for d in deps}|{HEAD[-1]}
        for label,cmd in cmds:
            require(label not in expected,'Repeated label in plan')
            parents[label]=prev;prev={label}
            expected[label]=cmd
    require(len(rows)==len(expected) and [r['step'] for r in rows[:5]]==list(HEAD),'Incomplete run')
    seen=set()
    for record in rows:
        label=record['step']
        require(label in expected and label not in seen and parents.get(label,set())<=seen,'Invalid step order: '+label)
        require(record['command']==portable(expected[label],out,cache),'Changed command: '+label)
        require(record['cwd']==('package' if label in HEAD[:2] else 'study/q1'),'Changed working directory')
        require(type(record['exit']) is int and record['exit']==0 and type(record['seconds']) in (int,float)
                and math.isfinite(record['seconds']) and record['seconds']>=0,'Invalid status')
        for stream in ('stdout','stderr'):
            require(digest(out/'logs'/(label+'.'+stream))==record[stream+'_sha256'],'Log changed: '+label)
        seen.add(label)
    require(seen==set(expected),'Missing steps')
def load_ledger(path):
    return [json.loads(line) for line in path.read_text(encoding='utf8').splitlines()]
def tree_index(out,seal):
    # A private index: includes retrieved files, trajectories, intermediate arrays and logs.
    path=out/'REPLAY.sha256'
    rows=[]
    for file in out.rglob('*'):
        require(not file.is_symlink(),'Linked run entry: '+str(file))
        if file in (path,out/'COMPLETE.json') or not file.is_file():continue
        name=file.relative_to(out)
        if '__pycache__' in name.parts or name.name in ('.DS_Store','Thumbs.db'):continue
        rel=name.as_posix()
        require('\r' not in rel and '\n' not in rel,'Ambiguous path')
        rows.append((rel,digest(file)))
    blob=''.join(h+'  '+rel+'\n' for rel,h in sorted(rows)).encode('utf8')
    if seal:
        with path.open('xb') as f:f.write(blob)
    require(path.read_bytes()==blob,'Replay file inventory changed; use an unchanged private run')
    print('PASS',len(rows),'private files; REPLAY.sha256',digest(path),flush=True)
    return dict(replay_tree=digest(path),replay_files=len(rows))
def replay(opt):
    started=time.monotonic()
    out,log=prepare(opt)
    work=out/'study';q=work/'q1';env=settings();jobs=opt.workers
    cache=opt.tank_cache.resolve() if opt.tank_cache else None
    def execute(name,cmd,cwd=q):
        then=time.monotonic()
        command=command_for(cmd)
        args=[PY,'-B','-X','utf8',*command]
        show=portable(cmd,out,cache)
        with MUTEX:print('START',name,*show,flush=True)
        sout=log/(name+'.stdout');serr=log/(name+'.stderr')
        with sout.open('xb') as so,serr.open('xb') as se:
            try:status=subprocess.run(args,env=env,cwd=cwd,stdout=so,stderr=se).returncode
            except OSError as exc:
                status=127;se.write((repr(exc)+'\n').encode('utf8'))
        secs=round(time.monotonic()-then,3)
        row=dict(step=name,cwd=('package' if cwd==ROOT else cwd.relative_to(out).as_posix()),command=show,seconds=secs,exit=status,
                 stdout_sha256=digest(sout),stderr_sha256=digest(serr))
        with MUTEX:
            with (log/'steps.jsonl').open('a',encoding='utf8',newline='\n') as f:print(json.dumps(row),file=f)
            print('DONE' if not status else 'FAIL',name,secs,'s',flush=True)
        if status:
            print(serr.read_text(encoding='utf8',errors='replace')[-2400:],file=sys.stderr)
            raise RuntimeError(f'{name} failed (exit {status}). See {log}. Start a clean rerun after diagnosis.')
    first=init_steps(jobs,out,opt.download)
    for name,cmd in first[:2]:execute(name,cmd,ROOT)
    for src in (ROOT/'q1').rglob('*'):
        if not src.is_file() or '__pycache__' in src.parts:continue
        dest=q/src.relative_to(ROOT/'q1')
        if not dest.exists():
            dest.parent.mkdir(exist_ok=True,parents=True)
            with dest.open('xb') as f:f.write(src.read_bytes())
        require(digest(dest)==digest(src),'Input conflict: '+dest.name)
    if not opt.download:
        local=q/'external_candidates/sampler/local'
        local.mkdir(exist_ok=False)
        shutil.copyfile(opt.rifle_raw,local/'rifle.tab')
        base=q/'external_na';raw=base/'raw';raw.mkdir(exist_ok=False)
        for line in (base/'RAW.sha256').read_text().splitlines():
            h,path=line.split('  ',1)
            src=opt.cape_raw/Path(path).name
            require(digest(src)==h,'Cape source mismatch: '+src.name)
            shutil.copyfile(src,raw/src.name)
    for name,cmd in first[2:]:execute(name,cmd)
    queue=make_plan(jobs,out,opt.download,cache)
    def chain(cmds):
        for label,cmd in cmds:execute(label,cmd)
    free=jobs;running={};done=set();errors={}
    all_jobs=set(queue)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        while queue or running:
            for key,(slots,parents,commands) in list(queue.items()):
                if parents<=done and slots<=free:
                    running[pool.submit(chain,commands)]=(key,slots)
                    free-=slots
                    del queue[key]
            if not running:break
            for future in wait(running,return_when=FIRST_COMPLETED).done:
                name,slots=running.pop(future);free+=slots
                if future.exception():errors[name]=str(future.exception())
                else:done.add(name)
    if errors or all_jobs!=done:
        raise RuntimeError('Failed: '+str(errors)+'; dependencies not run: '+str(list(queue)))
    verify_ledger(out,load_ledger(log/'steps.jsonl'),json.loads((log/'environment.json').read_bytes()),sorted(done))
    stats=compare(work)
    seal=tree_index(out,True)
    write(out/'COMPLETE.json',dict(**seal,verified=stats,chains=sorted(done),elapsed_s=round(time.monotonic()-started,3),
                                   input_manifest=digest(MAN),environment_hash=digest(log/'environment.json'),log_hash=digest(log/'steps.jsonl')))
    print('PASS complete clean run:',out,flush=True)
def check_run(out):
    result=json.loads((out/'COMPLETE.json').read_bytes());logs=out/'logs'
    require(result['input_manifest']==digest(MAN),'This run used a different archive')
    require(result['log_hash']==digest(logs/'steps.jsonl'),'Ledger changed')
    require(result['environment_hash']==digest(logs/'environment.json'),'Environment changed')
    spec=json.loads((logs/'environment.json').read_bytes())
    require(spec['manifest']==digest(MAN),'Environment manifest changed')
    rows=load_ledger(logs/'steps.jsonl')
    verify_ledger(out,rows,spec,result['chains'])
    require(compare(out/'study')==result['verified'],'Comparison changed')
    info=tree_index(out,False)
    require(all(result[k]==v for k,v in info.items()),'Output index mismatch')
    print('PASS replay ledger,',len(rows),'successful commands')
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    sub=cli.add_subparsers(dest='mode',required=True)
    sub.add_parser('verify')
    r=sub.add_parser('all')
    r.add_argument('--out',type=Path,required=True)
    r.add_argument('--workers',type=int,choices=range(1,19),default=8)
    r.add_argument('--download',action='store_true')
    r.add_argument('--cape-raw',type=Path);r.add_argument('--tank-cache',type=Path);r.add_argument('--rifle-raw',type=Path)
    t=sub.add_parser('check');t.add_argument('--out',type=Path,required=True)
    args=cli.parse_args()
    verify()
    if args.mode=='all':replay(args)
    elif args.mode=='check':check_run(args.out.resolve())
