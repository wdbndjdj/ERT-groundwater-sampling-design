"""Cape Cod eligibility audit. Frozen actions only. Never fits or revises a survey."""
from __future__ import annotations
from pathlib import Path
from datetime import date, timedelta
from fractions import Fraction as Q
from statistics import median, mean
from collections import defaultdict
from itertools import combinations
from hashlib import sha256
from importlib.util import spec_from_file_location, module_from_spec
import csv, json, sys, argparse
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
START = date(2002,7,16)
DAY = timedelta(days=1)
PRE = START - DAY*5
WATER = 'external_na/derived/water.csv'
CHANNEL = 'external_na/derived/water_channels.csv'
GEOM = 'sampling/electrical/geometry.csv'
FIT = 'sampling/electrical/fit.csv'
DEPTH = 'sampling/depth/actions.csv'
ORIG = 'sampling/water_score/actions.csv'
UPPER = 'sampling/resolution/actions.csv'
CHECK = 'sampling/resolution/daily.csv'
SOLVER = 'thresholds/envelope.py'
INPUTS = [WATER,CHANNEL,GEOM,FIT,DEPTH,ORIG,UPPER,CHECK,SOLVER,
          'sampling/electrical/lock.json','sampling/depth/lock.json','protocols/07_sampling.md']
POLICIES = ('B','K','F','Z','ZK','smooth','upper','persistence')

def require(ok,msg):
    if not ok:
        raise ValueError(msg)

def digest(p):
    return sha256(p.read_bytes()).hexdigest()

def records(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f)

def write(path,rows):
    with path.open('w', encoding='utf8', newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def pre_inventory(depths,rows):
    # Reads no post-baseline conductance field. Nothing in the function depends on
    # a future date, a fitted rank, or post-baseline completion.
    base = {j:[] for j in depths}
    for row in rows:
        d=date.fromisoformat(row['nominal_datetime'][:10])
        if PRE<=d<START:
            for j in depths:
                if row[j].strip():
                    base[j].append(Q(row[j]))
    full=tuple(j for j in depths if len(base[j])==5)
    inside=tuple(j for j in full if 6<=depths[j]<30)
    return base,inside,full

def local_actions(q1,ports,dates):
    choices=defaultdict(dict)
    def pairs(row):
        return tuple(tuple(ports[i] for i in pair) for pair in json.loads(row['sets']))
    def add(t,name,p):
        require(t in dates and name not in choices[t] and p and len(p)==len(set(p)), 'bad action key')
        require(all(len(x)==2 and len(set(x))==2 and set(x)<=set(ports) for x in p), 'illegal action')
        choices[t][name]=p
    for r in records(q1/DEPTH):
        if r['k']=='2':
            add(date.fromisoformat(r['date']),r['model'],pairs(r))
    for r in records(q1/ORIG):
        if r['model'] in ('B','K','F','smooth','persistence'):
            p=tuple(tuple(a.split('+')) for a in r['ports'].split(';'))
            d=date.fromisoformat(r['decision'])
            if r['model'] in ('B','K'):
                require(choices[d][r['model']]==p,'primary action mismatch')
            else:
                add(d,r['model'],p)
    for r in records(q1/UPPER):
        if (r['width'],r['readout'],r['k'],r['precision'])==('4','block','2','8'):
            d=date.fromisoformat(r['date'])
            if r['model']=='upper':
                add(d,'upper',pairs(r))
            elif r['model'] in ('B','K','Z','ZK'):
                require(choices[d][r['model']]==pairs(r),'resolution action mismatch')
    require(set(choices)==set(dates) and all(set(x)==set(POLICIES) for x in choices.values()),'incomplete frozen panel')
    return choices

def target_records(q1,dates,full):
    table=defaultdict(list)
    want={d+DAY for d in dates}
    for r in records(q1/WATER):
        t=date.fromisoformat(r['nominal_datetime'][:10])
        if t in want and any(r[j].strip() for j in full):
            table[t].append({j:Q(r[j]) if r[j].strip() else None for j in full})
    require(set(table)==want,'a target day is absent')
    return table

def outcomes(table,base,full,mode):
    y={}
    counts={}
    for t,rows in table.items():
        sub=[r for r in rows if mode!="complete15" or all(r[j] is not None for j in full)]
        increments={}
        count={}
        for j in full:
            v=[r[j] for r in sub if r[j] is not None]
            require(v, f'missing target for {t} {j}, never silently discard it')
            if mode in ("missing_low","missing_high") and len(v)<len(sub):
                require(len(v)>len(sub)//2 and j=="mls_W","median unbounded or unexpected missing port")
                # For the median, substituting an observed extreme gives the same result
                # as placing every missing entry at the corresponding infinity.
                v.extend([min(v) if mode=="missing_low" else max(v)]*(len(sub)-len(v)))
            increments[j]=max(Q(0),median(v)-median(base[j]))
            count[j]=len(v)
        counts[t]=count
        y[t]=increments
    return y,counts

def load_solver(q1):
    spec=spec_from_file_location('eligibility_envelope', q1/SOLVER)
    mod=module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def evaluate(q1,out):
    out.mkdir(parents=True,exist_ok=True)
    hashes={p:digest(q1/p) for p in INPUTS}
    for p in (GEOM,FIT,DEPTH):
        lock=json.loads((q1/p).with_name('lock.json').read_text())
        require(lock['files'][Path(p).name]==hashes[p],f'lock mismatch {p}')
    depth={r['channel']:Q(r['depth_m']) for r in records(q1/CHANNEL) if r['channel'].startswith('mls_')}
    base,zone,full=pre_inventory(depth,records(q1/WATER))
    geom=tuple(r['channel'] for r in records(q1/GEOM))
    require(len(depth)==len(full)==15 and zone==geom and len(zone)==13,'eligibility inventory')
    require(all(depth[r['channel']]==Q(r['depth_m']) for r in records(q1/GEOM)),'depth alignment')
    dates=sorted(set(date.fromisoformat(r['date']) for r in records(q1/FIT)))
    require(len(dates)==15 and dates[0]==START,'calendar from electrical data')
    schedules=local_actions(q1,geom,dates)
    outer=[j for j in full if j not in zone]
    supports={'in_domain':zone, 'plus_5.43':tuple(j for j in full if j!=outer[1]),
              'plus_31.05':tuple(j for j in full if j!=outer[0]), 'all_ports':full}
    fmt=lambda pair:'+'.join(f'{float(depth[j]):.2f}' for j in pair)
    write(out/'inventory.csv',[dict(port=j,depth_m=float(depth[j]),n_pre=len(base[j]),
        pre_eligible=int(j in full),in_domain=int(j in zone),original=int(j in geom)) for j in depth])
    table=target_records(q1,dates,full)
    coverage=[]
    for t in sorted(table):
        rows=table[t]
        for j in full:
            coverage.append(dict(target=t,depth_m=float(depth[j]),profile_rows=len(rows),
                     observed=sum(r[j] is not None for r in rows),complete15=sum(None not in r.values() for r in rows)))
    write(out/'target_coverage.csv',coverage)
    solver=load_solver(q1)
    losses,ranking,daily,curveout,certs=[],[],[],[],{}
    gold={(date.fromisoformat(r['date']),r['model']):float(r['regret']) for r in records(q1/CHECK)
          if (r['width'],r['readout'],r['k'],r['precision'])==('4','block','2','8')}
    nmatch=0
    for mode in ('all_available','complete15','missing_low','missing_high'):
        y,counts=outcomes(table,base,full,mode)
        for label,pool in supports.items():
            if mode.startswith('missing_') and label!='all_ports':
                continue
            tag=mode+'_'+label
            alts=tuple(combinations(pool,2))
            cap={}
            pay={}
            details=[]
            for d in dates:
                t=d+DAY
                m=y[t]
                cap[t]=max(m[j] for j in pool)
                pay[t]={pair:max(m[j] for j in pair) for pair in alts}
                row=dict(availability=mode,pool=label,decision=d,target=t,
                         maximum=cap[t],added_to_13=cap[t]-max(m[j] for j in zone),
                         top_depths_m=fmt([j for j in pool if m[j]==cap[t]]))
                for p in POLICIES:
                    u=mean(pay[t][pair] for pair in schedules[d][p])
                    row[p]=cap[t]-u
                    if mode=='all_available' and label=='in_domain' and p in ('B','K','Z','ZK'):
                        require(abs(float(row[p])-gold[d,p])<1e-9,'reported score mismatch')
                        nmatch+=1
                row['K_minus_Z']=row['K']-row['Z']
                details.append(row)
                daily.append(row)
            means={a:mean(cap[t]-pay[t][a] for t in cap) for a in alts}
            best=min(means.values())
            winners=[a for a in alts if means[a]==best]
            for a in alts:
                ranking.append(dict(availability=mode,pool=label,depths_m=fmt(a),uses_outside=int(bool(set(a)-set(zone))),
                                    mean_shortfall=means[a],decimal=float(means[a]),optimal=int(a in winners)))
            grid=sorted({Q(0)}|{m[j] for m in y.values() for j in pool})
            fixed=[[Q(sum(pay[t][a]>s for t in cap),len(dates)) for s in grid] for a in alts]
            certs[tag]={}
            for p in POLICIES:
                h=[mean(Q(sum(pay[d+DAY][a]>s for a in schedules[d][p]),len(schedules[d][p])) for d in dates) for s in grid]
                proof,ceil=solver.game(h,[fixed])
                value=proof['D']
                avg=mean(r[p] for r in details)
                require(solver.integral(h,grid)==mean(cap.values())-avg,'area identity')
                certs[tag][p]=dict(gamma=str(value),threshold_weights={str(grid[k]):str(v) for k,v in proof['utility'].items()},
                    rival_weights={fmt(alts[k]):str(v) for k,v in proof['strategy'].items()},
                    dominators=[fmt(alts[a[0]]) for a in proof['dominators']])
                for s,v,f in zip(grid,h,ceil):
                    curveout.append(dict(availability=mode,pool=label,policy=p,cutoff=s,scheduled=v,best_at_cutoff=f))
                losses.append(dict(availability=mode,pool=label,n_ports=len(pool),fixed_pairs=len(alts),
                    n_dates=len(details),n_cutoffs=len(grid),policy=p,maximum_mean=mean(cap.values()),
                    added_to_13=mean(r['added_to_13'] for r in details),n_above_13=sum(r['added_to_13']>0 for r in details),
                    shortfall=avg,decimal=float(avg),best_fixed=best,winners_m='|'.join(fmt(a) for a in winners),
                    single_cutoff=proof['pure_threshold'],gamma=value,dominators=proof['dominating']))
            print(tag,'pairs',len(alts),'mean maximum',mean(cap.values()),'best',best,[fmt(a) for a in winners])
            for r in losses[-len(POLICIES):]:
                print(' ',r['policy'],'shortfall',r['shortfall'],'one threshold',r['single_cutoff'],'gamma',r['gamma'])
    require(nmatch==60,'missing primary audit')
    for name,data in [('summary',losses),('fixed_pairs',ranking),('daily',daily),('curves',curveout)]:
        write(out/(name+'.csv'),data)
    (out/'certificates.json').write_text(json.dumps(certs,indent=2)+'\n',encoding='utf8')
    require(hashes=={p:digest(q1/p) for p in INPUTS},'input changed')
    (out/'input_sha256.json').write_text(json.dumps(hashes,indent=2)+'\n',encoding='utf8')
    print('Matched',nmatch,'primary daily scores. All input hashes stable.')

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--q1',type=Path,default=HERE.parents[2])
    cli.add_argument('--out',type=Path,default=HERE/'results')
    arg=cli.parse_args()
    evaluate(arg.q1.resolve(),arg.out.resolve())
