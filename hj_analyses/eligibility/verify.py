"""Independent check of emitted eligibility scores and exact minimax witnesses.
Uses standard-library arithmetic only. Reads saved daily decisions and water rows.
"""
from datetime import date, timedelta
from collections import defaultdict
import argparse,csv,json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import median,mean
from hashlib import sha256
HERE=Path(__file__).resolve().parent

def read(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def verify(q1,out):
    sha=json.loads((out/'input_sha256.json').read_text())
    for f,h in sha.items():
        assert sha256((q1/f).read_bytes()).hexdigest()==h
    link={r['channel']:r['depth_m'] for r in read(q1/'external_na/derived/water_channels.csv') if r['depth_m']}
    raw=read(q1/'external_na/derived/water.csv')
    d0=date(2002,7,16)
    dates=[d0+timedelta(days=i) for i in [*range(11),12,14,16,18]]
    assert set(dates)==set(date.fromisoformat(r['date']) for r in read(q1/'sampling/electrical/fit.csv'))
    rows=defaultdict(list)
    for r in raw:
        t=date.fromisoformat(r['nominal_datetime'][:10])
        if any(r[j] for j in link):
            rows[t].append({x:F(r[j]) if r[j] else None for j,x in link.items()})
    base=[r for t,a in rows.items() if date(2002,7,11)<=t<d0 for r in a]
    assert len(base)==5 and all(None not in r.values() for r in base)
    depths=list(link.values())
    ref={x:median(r[x] for r in base) for x in depths}
    zone=[x for x in depths if 6<=float(x)<30]
    assert len(depths)==15 and len(zone)==13
    assert [r['depth_m'] for r in read(q1/'sampling/electrical/geometry.csv')]==zone
    inventory=read(out/'inventory.csv')
    assert all(int(r['pre_eligible'])==1 and int(r['n_pre'])==5 and int(r['in_domain'])==int(r['original']) for r in inventory)
    assert [r['port'] for r in inventory]==list(link)
    day=timedelta(days=1)
    targets=[d+day for d in dates]
    profiles=[r for t in targets for r in rows[t]]
    assert len(profiles)==165 and sum(None not in r.values() for r in profiles)==161
    assert {x for r in profiles for x in depths if r[x] is None}=={'31.05'}
    assert min(sum(r[x] is not None for r in rows[t]) for t in targets for x in zone)==5
    assert min(sum(r[x] is not None for r in rows[t]) for t in targets for x in depths)==4
    # A hostile missing or altered post-event row cannot change eligibility.
    from eligibility import pre_inventory
    depth_m={k:F(x) for k,x in link.items()}
    safe=pre_inventory(depth_m,[r for r in raw if r['nominal_datetime'][:10]<'2002-07-16'])
    hostile=[r if r['nominal_datetime'][:10]<'2002-07-16' else dict(nominal_datetime=r['nominal_datetime']) for r in raw]
    assert safe==pre_inventory(depth_m,hostile)==pre_inventory(depth_m,raw)
    # Independently reconstruct choices using the alternate resolution ledger when available.
    acts=defaultdict(dict)
    for r in read(q1/'sampling/resolution/actions.csv'):
        if (r['width'],r['readout'],r['k'],r['precision'])==('4','block','2','8'):
            acts[r['model']][date.fromisoformat(r['date'])+day]=['+'.join(zone[j] for j in a) for a in json.loads(r['sets'])]
    for r in read(q1/'sampling/water_score/actions.csv'):
        if r['model'] in ('F','smooth','persistence'):
            acts[r['model']][date.fromisoformat(r['decision'])+day]=['+'.join(link[j] for j in a.split('+')) for a in r['ports'].split(';')]
    assert all(len(d)==15 for d in acts.values())
    assert all(a==['10.85+12.77'] for a in acts['upper'].values())
    assert sum(acts['Z'][t]==acts['upper'][t] for t in targets)==14
    print('All 15 ports have five baseline observations. The 13 in-domain ports match the archive.')
    print('Changing or removing post-event rows leaves the port inventory unchanged.')
    print('All 15 target dates are available. 161/165 complete target rows. Four missing values at 31.05 m.')
    certs=json.loads((out/'certificates.json').read_text())
    summaries=read(out/'summary.csv')
    daily=read(out/'daily.csv')
    fixedrows=read(out/'fixed_pairs.csv')
    curves=read(out/'curves.csv')
    assert len(summaries)==80 and len(daily)==150 and len(certs)==10
    variants=[(m,p) for m in ['all_available','complete15'] for p in ['in_domain','plus_5.43','plus_31.05','all_ports']]
    variants.extend([('missing_low','all_ports'),('missing_high','all_ports')])
    bounds={}
    def listed(dataset):
        return [r for r in dataset if r['availability']==mode and r['pool']==pool]
    for mode,pool in variants:
        eligible=zone + [x for x in ('5.43','31.05') if pool=='all_ports' or pool=='plus_'+x]
        eligible.sort(key=float)
        alternatives={'+'.join(e):e for e in combinations(eligible,2)}
        y={}
        for t in targets:
            y[t]={}
            for x in eligible:
                rawvals=[r[x] for r in rows[t] if mode!='complete15' or None not in r.values()]
                observed=[z for z in rawvals if z is not None]
                if mode.startswith('missing_') and None in rawvals:
                    assert rawvals.count(None)==1
                    # Calculate attainable extremes independently using signed infinity sentinels.
                    observed.append(float('-inf') if mode=='missing_low' else float('inf'))
                y[t][x]=max(F(0),median(observed)-ref[x])
        if mode.startswith('missing_'):
            bounds[mode]=y
        grid=sorted({F(0)}|{v for profile in y.values() for v in profile.values()})
        maxdaily={t:max(y[t].values()) for t in targets}
        response={a:{t:max(y[t][i],y[t][j]) for t in targets} for a,(i,j) in alternatives.items()}
        losses={a:mean(maxdaily[t]-z for t,z in measures.items()) for a,measures in response.items()}
        win=min(losses.values())
        assert len(listed(fixedrows))==len(losses)
        assert {r['depths_m']:F(r['mean_shortfall']) for r in listed(fixedrows)}==losses
        fixed={a:{s:F(sum(z>s for z in values.values()),15) for s in grid} for a,values in response.items()}
        pointwise={s:max(h[s] for h in fixed.values()) for s in grid}
        audit=listed(daily)
        assert len(audit)==15
        panel=listed(summaries)
        assert len(panel)==8
        for row in panel:
            p=row['policy']
            actions=acts[p]
            prizes={t:[response[a][t] for a in actions[t]] for t in targets}
            gap={t:maxdaily[t]-mean(prizes[t]) for t in targets}
            assert F(row['shortfall'])==mean(gap.values())
            assert F(row['best_fixed'])==win
            assert set(row['winners_m'].split('|'))=={a for a in alternatives if losses[a]==win}
            assert {date.fromisoformat(r['target']):F(r[p]) for r in audit}==gap
            h={s:mean(F(sum(v>s for v in prizes[t]),len(prizes[t])) for t in targets) for s in grid}
            assert {F(r['cutoff']):(F(r['scheduled']),F(r['best_at_cutoff'])) for r in listed(curves) if r['policy']==p}=={s:(h[s],pointwise[s]) for s in grid}
            assert F(row['single_cutoff'])==max(h[s]-pointwise[s] for s in grid)
            cert=certs[mode+'_'+pool][p]
            weights={F(s):F(w) for s,w in cert['threshold_weights'].items()}
            rivals={a:F(w) for a,w in cert['rival_weights'].items()}
            assert all(w>0 for w in [*weights.values(),*rivals.values()]) and sum(weights.values())==sum(rivals.values())==1
            # The threshold lottery bounds the maximin from below. The fixed-pair
            # lottery bounds it from above. Equality proves optimality directly.
            lower=min(sum(w*(h[s]-v[s]) for s,w in weights.items()) for v in fixed.values())
            upper=max(h[s]-sum(w*fixed[a][s] for a,w in rivals.items()) for s in grid)
            assert lower==upper==F(row['gamma'])==F(cert['gamma'])
            assert set(cert['dominators'])=={a for a,v in fixed.items() if all(v[s]>=h[s] for s in grid)}
        assert all(r['upper']==r['Z'] for r in audit)
        if mode!='complete15':
            assert mean(F(r['K_minus_Z']) for r in audit)==F(277,9)
        if pool=='all_ports':
            assert all(r['winners_m']=='12.77+31.05' for r in panel)
            assert certs[mode+'_'+pool]['smooth']['dominators']==['9.09+31.05']
        print(mode,pool,len(grid),'cutoffs',len(losses),'pairs','8 exact certificates checked')
    low,high=bounds['missing_low'],bounds['missing_high']
    changing=[(t,x,low[t][x],high[t][x]) for t in targets for x in depths if low[t][x]!=high[t][x]]
    assert len(changing)==1 and changing[0][1]=='31.05' and changing[0][3]-changing[0][2]==F(1,2)
    print('One deep-port daily increase varies by 0.5 across completion bounds.')
    print('PASS: 80 exact lower/upper certificates, all curves, 1,200 daily losses and',len(fixedrows),'fixed-pair scores.')
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--q1',type=Path,default=HERE.parents[2])
    cli.add_argument('--out',type=Path,default=HERE/'results')
    a=cli.parse_args()
    if not __debug__:
        raise SystemExit('Run without -O to enable assertions')
    verify(a.q1,a.out)
