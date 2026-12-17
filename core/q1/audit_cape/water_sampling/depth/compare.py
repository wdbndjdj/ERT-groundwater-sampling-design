"""Read-only comparison with the *finished* production 09 tables.

No production module is imported. The validation starts from the audited
families, calendar, water observations and survey-level electrical exports.
This verifies aggregation and decisions, not independent electrical refits.
"""
from pathlib import Path
from datetime import date
from fractions import Fraction as F
from statistics import mean
from collections import Counter, defaultdict
from itertools import product
from hashlib import sha256
import sys, csv, json
P = Path(__file__).resolve().parent
sys.path.insert(0, str(P.parent))
from source import BOOK, PROT, START, DECISIONS, extract, sha
from orders import complete, evals
from water_control import calendar, SCHEMES
import geometry

CANONICAL = '52b7c321b83bfe8a613fc6368b2a7fdef0eeed46562ecd5029912dcacfe9a50d'
CASES = dict(main='primary', signed='signed', mean='means', same='same_day',
             omit0='omit_day0', min3='min3', one='budget1', four='budget4')
MODELS = ('B','K','Z','ZK')
PAIRS = (('B','Z'), ('K','Z'), ('K','ZK'), ('Z','ZK'), ('B','K'))
METRICS = ('mdae','mae','p90')
FIELDS = ('oracle','utility','regret','equal_best','floor','selection','floor_B','floor_Z')
BUDGET = (1,2,4)

def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def index(rows, *cols):
    out = {tuple(r[c] for c in cols):r for r in rows}
    assert len(out) == len(rows), cols
    return out

def family(subsets):
    q = tuple(sorted(tuple(sorted(t)) for t in subsets))
    assert q and len(q)==len(set(q)) and all(len(t)==len(set(t)) for t in q)
    return q

def reference(g):
    h = sha256(json.dumps(g,sort_keys=True,separators=(',',':')).encode('ascii')).hexdigest()
    assert h == CANONICAL, 'Action classes differ from the pre-comparison geometry.'
    return {int(k):{scope:{family([[i-1 for i in t] for t in g['families'][j]]) for j in ids}
                    for scope,ids in groups.items()} for k,groups in g['classes'].items()}

def compare(g, book=BOOK, sampling=P.parents[2]/'sampling'):
    independent = reference(g)
    d = sampling/'depth'
    s = sampling/'water_score'
    lock = json.loads((d/'lock.json').read_text(encoding='utf8'))
    assert lock['protocol']==sha(PROT/'09_depth.md') and lock['script']==sha(sampling/'depth.py')
    assert lock['missing_actions']==0 and lock['n_outer']==720 and lock['n_all']==120
    assert lock['max_gradient']<1e-8 and lock['max_error_vs07']<1e-9
    assert lock['matrix_reconstruction']<1e-12
    names = ('features','catalogue','folds','profiles','dates','actions','phases')
    for n in names:
        f=d/(n+'.csv')
        assert sha(f)==lock['files'][f.name],f
    tables={n:read(d/(n+'.csv')) for n in names}
    diff=defaultdict(float)
    checked=Counter()
    def match(label,row,**data):
        for field,value in data.items():
            if isinstance(value,(str,int)):
                assert row[field]==str(value),(label,field,row[field],value)
            else:
                gap=abs(float(row[field])-float(value))
                assert gap<1e-10,(label,field,gap,row[field],value)
                diff[label]=max(diff[label],gap)
        checked[label]+=1

    depths,labels,rows,_ = extract(book)
    cols=['mls_'+name for name in labels]
    cells, points = geometry.make_features()
    assert tuple(g['depth_cm'])==tuple(100*h for h in depths)
    assert len(tables['features'])==len(cols)==13
    for j,row in enumerate(tables['features']):
        a=g['layers'][j]; cell=cells[a]
        match('features',row,port=cols[j],depth_m=depths[j],layer=a,unsplit=cell['whole'],
              z1=cell['upper'],z2=cell['lower'])
    assert diff['features']<1e-12
    catalogue={k:{} for k in BUDGET}
    for row in tables['catalogue']:
        k=int(row['k']); num=int(row['policy'])
        q=family(json.loads(row['sets']))
        assert num not in catalogue[k] and q in independent[k]['split']
        catalogue[k][num]=q
        kind,vector=json.loads(row['witness'])
        scores=[geometry.dot(points[a],vector) for a in g['layers']]
        assert complete(scores,k,False)==q
        match('catalogue',row,n_sets=len(q),also_unsplit=int(q in independent[k]['single']))
    for k,bank in catalogue.items():
        assert len(bank)==len(set(bank.values()))
        assert set(bank.values())==independent[k]['split']
        assert independent[k]['single'] <= set(bank.values())
        assert independent[k]['exact'] <= set(bank.values())
        assert lock['catalogue'][str(k)]==dict(rays=26,policies=len(bank),original=3,nested=True)
    dates=index(tables['dates'],'date','model')
    phases=index(tables['phases'],'phase','model')
    actions=index(tables['actions'],'date','model','k')
    folds=index(tables['folds'],'survey','model','fold')
    profiles=index(tables['profiles'],'survey','model')
    assert (len(folds),len(profiles),len(dates),len(phases),len(actions))==(720,120,60,16,180)
    grouped=defaultdict(list)
    for (survey,model),r in profiles.items():
        grouped[r['date'],model].append(survey)
    assert len(grouped)==60
    policy={}
    averages=defaultdict(list)
    for day,model in product(DECISIONS,MODELS):
        t=day.isoformat(); delta=(day-START).days
        phase='near' if delta<3 else 'passage' if delta<6 else 'late'
        surveys=grouped[t,model]
        assert surveys and set(surveys)==set(grouped[t,'B'])
        bysurvey=[profiles[n,model] for n in surveys]
        cv=[folds[n,model,str(h)] for n in surveys for h in range(1,7)]
        assert all(r['date']==t for r in cv)
        for n in surveys:
            for h in range(1,7):
                k0=folds[n,model,str(h)]
                for f in ('ntrain','ntest'):
                    assert int(k0[f])>0 and k0[f]==folds[n,'B',str(h)][f]
        scores={c:mean(float(r[c]) for r in bysurvey) for c in cols}
        metrics={c:mean(float(r[c]) for r in cv) for c in METRICS}
        info=dict(day=delta,phase=phase,n_surveys=len(surveys))
        match('dates',dates[t,model],**info,**scores,**metrics)
        for key in (phase,'all'):
            averages[key,model].append(metrics)
        for k in BUDGET:
            row=actions[t,model,str(k)]; num=int(row['policy'])
            q=complete(tuple(scores.values()),k)
            assert q==family(json.loads(row['sets']))==catalogue[k][num]
            if model in ('B','K'):
                assert q in independent[k]['single']
            policy[t,model,k]=num
            match('actions',row,n_sets=len(q),**info)
    for key,items in averages.items():
        match('phases',phases[key],n_dates=len(items),**{c:mean(r[c] for r in items) for c in METRICS})

    reference_files={n:s/('frontier_'+n+'.csv') for n in ('daily','summary','opportunities','shifts')}
    def load(name,*cols):
        return index(read(reference_files[name]),'variant',*cols)
    daily=load('daily','date','model')
    aggregate=load('summary','model')
    potential=load('opportunities','date','policy')
    shifts=load('shifts','base','alternative')
    results={}; changes={}
    for v in SCHEMES:
        variant=CASES[v.label]; k=v.k
        days,_,_=calendar(rows,v)
        permodel=defaultdict(list)
        for day,obs in sorted(days.items()):
            t=day.isoformat(); mx=obs['best']
            info=dict(k=k,target=obs['target'].isoformat(),oracle=mx)
            values={}
            for num,q in catalogue[k].items():
                val=evals(obs['distribution'],q)
                values[num]=dict(utility=val['utility'],regret=val['regret'],equal_best=val['hit'])
                ref=potential.pop((variant,t,str(num)))
                match('opportunities',ref,**info,**values[num],original=int(q in independent[k]['single']))
            floor0=min(r['regret'] for i,r in values.items() if catalogue[k][i] in independent[k]['single'])
            floor1=min(r['regret'] for r in values.values())
            assert floor1<=floor0
            for m in MODELS:
                num=policy[t,m,k]
                floor=floor0 if m in ('B','K') else floor1
                gap=values[num]['regret']-floor
                assert gap>=0
                record=dict(**info,**values[num],floor=floor,selection=gap,floor_B=floor0,floor_Z=floor1,policy=num)
                match('daily',daily.pop((variant,t,m)),**record)
                permodel[m].append(record)
        results[variant]={}
        for m,records in permodel.items():
            stats={f:mean(r[f] for r in records) for f in FIELDS}
            assert stats['regret']==stats['floor']+stats['selection']
            match('summary',aggregate.pop((variant,m)),n=len(days),k=k,**stats)
            results[variant][m]={f:float(x) for f,x in stats.items()}
        changes[variant]={}
        for a,b in PAIRS:
            pairs=list(zip(permodel[a],permodel[b],strict=True))
            gains=[ra['regret']-rb['regret'] for ra,rb in pairs]
            stats=dict(gain=mean(gains),win=sum(x>0 for x in gains),tie=gains.count(0),
                       loss=sum(x<0 for x in gains),same_action=sum(r['policy']==w['policy'] for r,w in pairs))
            for n in (1,2):
                deleted=[(sum(gains)-sum(gains[i:i+n]))/(len(gains)-n) for i in range(len(gains)-n+1)]
                stats['min_leave'+str(n)]=min(deleted)
                stats['max_leave'+str(n)]=max(deleted)
            match('shifts',shifts.pop((variant,a,b)),k=k,**stats)
            changes[variant][a+' to '+b]={f:float(x) if isinstance(x,F) else x for f,x in stats.items()}
    assert not any([daily,aggregate,potential,shifts])
    assert checked['daily']==476 and checked['catalogue']==37
    return dict(geometry_semantic_sha256=CANONICAL,workbook=sha(book),production_lock=sha(d/'lock.json'),
                production_code={n:sha(sampling/n) for n in ('depth.py','frontier.py')},
                production_frontier={f.name:sha(f) for f in reference_files.values()},
                scope='Readback from fold and profile exports, no independent electrical refits.',
                n_folds=len(folds),n_profiles=len(profiles),checked=dict(checked),max_absolute_error=dict(diff),
                summaries=results,paired_comparisons=changes)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    import floors
    result=compare(floors.locked())
    dst=P/'comparison.json'
    dst.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    assert json.loads(dst.read_text())==result
    print(result['checked'],result['max_absolute_error'])
    print(result['summaries']['primary'])
    print(dst,sha(dst))
