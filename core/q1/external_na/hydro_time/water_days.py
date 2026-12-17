"""Calendar classification from water data only; no survey table or model inputs."""
from argparse import ArgumentParser
from datetime import datetime,timedelta
from hashlib import sha256
from pathlib import Path
from statistics import median
from itertools import product
from collections import defaultdict
import csv,json

P=Path(__file__).resolve().parent
def digest(p):return sha256(p.read_bytes()).hexdigest()
def table(p):
    with p.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        out=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');out.writeheader();out.writerows(rows)
def stamp(t):return t.isoformat(timespec='minutes')
def consensus(v):return 'H' if all(v) else 'L' if not any(v) else '?'
def classify(src,out):
    out.mkdir(exist_ok=True,parents=True)
    plan=digest(P/'PLAN.md');assert plan==(P/'PLAN.sha256').read_text().split()[0]
    water=src/'water.csv';channels=src/'water_channels.csv'
    r=table(water);d={x['channel']:x for x in table(channels)}
    ports=[k for k,v in d.items() if v['depth_m']]
    assert len(ports)==15 and d['mls_O']['depth_m']=='16.43' and d['mls_O']['source_column']=='M'
    assert d['OUTLET']['source_column']=='V' and all(v['unit']=='uS/cm' for v in d.values())
    times=[datetime.fromisoformat(x['nominal_datetime']) for x in r]
    assert times==sorted(set(times)) and len(times)==231
    origins=[t-timedelta(hours=float(row['workbook_hours'])) for row,t in zip(r,times) if row['workbook_hours']]
    assert len(set(origins))==1 and len(origins)==222
    zero=origins[0];data=defaultdict(list)
    for row,t in zip(r,times):
        def scalar(key):return float(row[key]) if row[key] else None
        vals=[scalar(k) for k in ports]
        v={'C':scalar('mls_O'),'A':None if None in vals else sum(vals)/len(vals),'O':scalar('OUTLET')}
        for k,x in v.items():
            if x is not None:data[k].append((t,x))
    info={};ref={}
    for k,tv in data.items():
        pre=[(t,v) for t,v in tv if t<zero];post=[(t,v) for t,v in tv if t>=zero]
        last24=[v for t,v in pre if t>=zero-timedelta(days=1)]
        ref[k]={'last':pre[-1][1],'median24':median(last24),'median_all':median([v for t,v in pre])}
        info[k]=dict(n_pre=len(pre),n_pre24=len(last24),n_post=len(post),last_pre=stamp(pre[-1][0]),references=ref[k])
    assert len(data['C'])==230 and len(data['O'])==219 and len(data['A'])==225
    daily=[];settings=[]
    for j in range(1+(times[-1].date()-times[0].date()).days):
        date=times[0].date()+timedelta(days=j)
        for stage in (['pre','post'] if date==zero.date() else ['pre' if date<zero.date() else 'post']):
            record={'date':date.isoformat(),'stage':stage}
            for k in ('C','A','O'):
                today=[(t,v) for t,v in data[k] if t.date()==date and (t<zero)==(stage=='pre')]
                vals=[v for t,v in today]
                span=(today[-1][0]-today[0][0]).total_seconds()/3600 if vals else 0
                valid=len(vals)>=3 and span>=6 and stage=='post'
                centre=median(vals) if vals else None
                point={'n':len(vals),'start':stamp(today[0][0]) if vals else None,'end':stamp(today[-1][0]) if vals else None,
                       'span_h':span if vals else None,'min':min(vals) if vals else None,'max':max(vals) if vals else None,
                       'median':centre,'delta':centre-ref[k]['last'] if vals else None}
                if valid:
                    flags=[];sample_flags=[]
                    for (name,r0),inc in product(ref[k].items(),[10,20,30]):
                        labels=[v>=r0+inc for v in vals]
                        above=centre>=r0+inc
                        settings.append(dict(date=date.isoformat(),series=k,reference=name,increment=inc,threshold=r0+inc,
                                             median_state='H' if above else 'L',all_samples=consensus(labels)))
                        flags.append(above);sample_flags.extend(labels)
                    point.update(main='H' if centre>=ref[k]['last']+20 else 'L',median9=consensus(flags),samples9=consensus(sample_flags))
                    assert point['samples9'] in ('?',point['median9']) and point['median9'] in ('?',point['main'])
                else:
                    x='pre' if stage=='pre' else 'NA'
                    point.update(main=x,median9=x,samples9=x)
                record.update({k+'_'+metric:x for metric,x in point.items()})
            for pair in ('CO','AO'):
                for rule in ('main','median9','samples9'):
                    states=[record[k+'_'+rule] for k in pair]
                    record[pair+'_'+rule]='pre' if stage=='pre' else 'NA' if 'NA' in states else ''.join(states)
            daily.append(record)
    assert len(daily)==28
    write(out/'water_days.csv',daily);write(out/'water_rules.csv',settings)
    report=dict(plan=plan,input_sha256={x.name:digest(x) for x in [water,channels]},origin=stamp(zero),obs=len(r),series=info,
                rows=len(daily),checks=len(settings),output_sha256={n:digest(out/n) for n in ['water_days.csv','water_rules.csv']})
    (out/'water_only.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2))
if __name__=='__main__':
    p=ArgumentParser(description=__doc__);p.add_argument('--derived',type=Path,default=P.parent/'derived')
    p.add_argument('--output',type=Path,default=P);a=p.parse_args();classify(a.derived,a.output)
