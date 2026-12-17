"""Clean independent water/geometry verifier. Add --production after the field pipeline.

Only Python's standard library is used. No generated audit table is an input.
No production module is imported. The optional report contains summaries only.
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from shutil import copyfile
from statistics import mean
from tempfile import TemporaryDirectory
import json, math, subprocess, sys

if not __debug__:
    raise SystemExit('Run without -O or PYTHONOPTIMIZE; assertions are required.')
P=Path(__file__).resolve().parent
Q=P.parents[1]
sys.path.insert(0,str(P/'depth'))
from source import BOOK, PROT, START, DECISIONS, BASE, extract, sha
from orders import complete, static, stringify, evals, z_integrals
from water_control import SCHEMES, calendar, score_variant
from electrical_readback import combinatorial_check, LOW
from floors import expected
import compare

REFERENCE_07_ACTIONS='be05d68740679923d3867433b26994e94518494dc3ae1f964dd0097386acf601'
MODELS=LOW|{'background','informed','matched','smooth'}

def geometry_audit():
    """Build an action catalogue in isolation before opening the workbook."""
    with TemporaryDirectory(prefix='water_',dir=P) as directory:
        root=Path(directory)/'q1'
        d=root/'audit_cape'/'water_sampling'/'depth'
        d.mkdir(parents=True)
        for n in ('PLAN.md','PLAN.sha256','geometry.py'):
            copyfile(P/'depth'/n,d/n)
        (root/'protocols').mkdir()
        copyfile(PROT/'09_depth.md',root/'protocols'/'09_depth.md')
        subprocess.run([sys.executable,'-I','-S','-B','-X','utf8',str(d/'geometry.py')],
                       cwd=d,check=True,stdout=subprocess.DEVNULL)
        seal=json.loads((d/'geometry_lock.json').read_text(encoding='utf8'))
        assert seal['all_hulls_equal'] and seal['integer_gaps']==[0]*6
        assert seal['rays']==seal['sectors']==26
        for n,h in seal['files'].items():
            assert sha(d/n)==h
        g=json.loads((d/'frozen_actions.json').read_text(encoding='utf8'))
        compare.reference(g)  # canonical SHA-256 of all sets, not host-specific CSV bytes
        return g

def water_audit(book,g):
    depths,labels,rows,counts=extract(book)
    assert tuple(g['depth_cm'])==tuple(x*100 for x in depths)
    assert sum(counts.values())==231
    for j in range(13):
        assert sum(len(a) for (d,n),a in rows.items() if n==j)==230
        assert [len(rows.get((d,j),[])) for d in BASE]==[2,1,0,0,2]
    result={}; cohorts={}; n_checked=0
    for v in SCHEMES:
        case=compare.CASES[v.label]
        table=score_variant(v,depths,labels,rows)
        days,_,_=calendar(rows,v)
        cohorts[case]=days
        assert len(days)==(14 if v.omit0 else 15)
        summaries={r['rule']:r for r in table['summary']}
        rules=('uniform','shallow','midpoint','persistence','fixed_oracle')
        controls={n:float(summaries[n]['regret']) for n in rules}
        classes=g['classes'][str(v.k)]
        floors=defaultdict(list)
        date08={(r['date'],r['basis']):r['irreducible'] for r in table['structural_dates']}
        for day,s in days.items():
            by_policy={}
            for j in classes['split']:
                q=g['families'][j]
                utility,hit=expected(s['y'],q)
                check=evals(s['distribution'],[tuple(i-1 for i in a) for a in q])
                assert (utility,hit)==(check['utility'],check['hit'])
                by_policy[j]=s['best']-utility
                n_checked+=1
            for scope,ids in classes.items():
                floors[scope].append(min(by_policy[j] for j in ids))
            assert date08[day,'rounded']==floors['single'][-1]
            assert date08[day,'exact']==floors['exact'][-1]
            assert 0<=floors['split'][-1]<=min(floors['single'][-1],floors['exact'][-1])
        result[case]=dict(n=len(days),k=v.k,mean_best=float(summaries['uniform']['best']),
                          control_regret=controls,floors={k:float(mean(a)) for k,a in floors.items()},
                          split_zero_dates=floors['split'].count(0))
        if v.label=='main':
            ns=[i for s in days.values() for i in s['after']]
            assert (min(ns),max(ns))==(5,13) and all(s['best']>0 for s in days.values())
            assert sum(s['n_top']>1 for s in days.values())==1
            assert [a['depths_m'] for a in table['fixed_candidates'] if a['optimal']]==['12.77+16.43']
            assert summaries['persistence']['regret']==F(479,15)
            assert summaries['fixed_oracle']['regret']==F(61,2)
            assert summaries['midpoint']['regret']==95
            assert floors['split'].count(0)==11
    assert n_checked==1369
    return dict(checked_families=n_checked,variants=result),cohorts,depths,labels

def read07(folder,cohorts,depths,labels):
    """Validate the current export, then pin its actual 315 rounded selections."""
    lock=json.loads((folder/'lock.json').read_text(encoding='utf8'))
    assert lock['script']==sha(folder.parent/'rank.py')
    assert set(lock['protocol'])=={'07_sampling.md','08_vertical.md'}
    for n,h in lock['protocol'].items():
        assert sha(PROT/n)==h
    for n in ('geometry.csv','dates.csv'):
        assert sha(folder/n)==lock['files'][n]
    assert (lock['n_days'],lock['n_surveys'],lock['n_models'])==(15,30,7)
    assert lock['date_truncation_checks']==30 and not lock['ranking_differences']
    cells=z_integrals()
    z=[cells[int((h-6)//4)]['z'] for h in depths]
    geo=compare.read(folder/'geometry.csv')
    cols=['mls_'+n for n in labels]
    assert [r['channel'] for r in geo]==cols
    for j,r in enumerate(geo):
        assert F(r['depth_m'])==depths[j] and int(r['layer'])==(depths[j]-6)//4
        assert abs(float(r['vertical'])-z[j])<1e-12
    static_policy={k:static(depths,k) for k in compare.BUDGET}
    actions={}; priorities={}; residuals=[]; fingerprint=[]
    surveys=defaultdict(set)
    for row in compare.read(folder/'dates.csv'):
        m=row['model']; t=row['date']
        y=tuple(float(row[c]) for c in cols)
        assert all(math.isfinite(v) for v in y)
        assert (m,t) not in priorities
        priorities[m,t]=y
        surveys[t].add(int(row['n_surveys']))
        if m in LOW:
            b=y[-1]; a=y[5]-b
            sign='z_plus' if a>0 else ('z_minus' if a<0 else 'uniform')
            residuals.append(max(abs(x-b-a*p) for x,p in zip(y,z)))
        for k in compare.BUDGET:
            rounded=complete(y,k); native=complete(y,k,False)
            if m in LOW:
                assert rounded==static_policy[k][sign]
                assert native==static_policy[k][sign+'_exact' if sign!='uniform' else sign]
            actions[m,t,k]=(rounded,native)
            fingerprint.append((m,t,str(k),stringify(rounded)))
    assert set(priorities)=={(m,t.isoformat()) for m in MODELS for t in DECISIONS}
    assert all(len(group)==1 for group in surveys.values()) and sum(sum(g) for g in surveys.values())==30
    assert len(residuals)==45 and max(residuals)<1e-11
    pin=sha256(json.dumps(sorted(fingerprint),separators=(',',':')).encode('ascii')).hexdigest()
    assert pin==REFERENCE_07_ACTIONS, 'Regenerated electrical actions differ from the audited archive.'
    scores={}; checked=0
    for v in SCHEMES:
        case=compare.CASES[v.label]; scores[case]={}
        for m in sorted(MODELS):
            gap=[]; native_gap=[]
            for d,s in cohorts[case].items():
                t=d.isoformat(); a,b=actions[m,t,v.k]
                r=evals(s['distribution'],a)
                assert (r['utility'],r['hit'])==combinatorial_check(priorities[m,t],v.k,s['y'])
                gap.append(r['regret'])
                native_gap.append(evals(s['distribution'],b)['regret'])
                checked+=1
            scores[case][m]=dict(regret=float(mean(gap)),native_regret=float(mean(native_gap)))
    assert checked==833 and len(actions)==315
    return dict(production_lock=sha(folder/'lock.json'),action_sha256=pin,action_count=len(actions),
                cdf_checks=checked,max_affine_residual=max(residuals),variants=scores)

def audit(book,production):
    g=geometry_audit()
    water,cohorts,depths,labels=water_audit(book,g)
    report=dict(workbook_sha256=sha(book),geometry_sha256=compare.CANONICAL,
                family_counts={k:len(r['split']) for k,r in g['classes'].items()},water=water)
    if production:
        lab=Q/'sampling'
        a=read07(lab/'electrical',cohorts,depths,labels)
        b=compare.compare(g,book,lab)
        for case,summary in b['summaries'].items():
            for m in ('B','K'):
                assert abs(a['variants'][case][m]['regret']-summary[m]['regret'])<1e-10
            for m,scope in [('B','single'),('Z','split')]:
                assert abs(water['variants'][case]['floors'][scope]-summary[m]['floor'])<1e-10
        report.update(readback07=a,readback09=b)
    return report

if __name__=='__main__':
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('--workbook',type=Path,default=BOOK,help='original MLSdata2002.xls')
    cli.add_argument('--production',action='store_true',help='also compare finished 07 and 09 exports')
    cli.add_argument('--output',type=Path,help='write a new JSON file (existing paths are refused)')
    args=cli.parse_args()
    report=audit(args.workbook.resolve(),args.production)
    content=json.dumps(report,allow_nan=False,indent=2)+'\n'
    if args.output:
        with args.output.open('x',encoding='utf8',newline='\n') as stream:
            stream.write(content)
        assert json.loads(args.output.read_text(encoding='utf8'))==report
        print('PASS',args.output.resolve(),sha(args.output))
        print('Cases:',len(report['water']['variants']),'policy-date checks:',report['water']['checked_families'])
        if args.production:
            print('07 CDF:',report['readback07']['cdf_checks'],'09:',report['readback09']['checked'])
    else:
        print(content,end='')
