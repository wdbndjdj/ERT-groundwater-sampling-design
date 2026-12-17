"""Keep the 13-port decision fixed and expand only its observed comparator.

Use Python 3.10+ with assertions enabled. Supply the original MLSdata2002.xls.
Singha (2019), HydroShare DOI 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1,
CC BY-NC 4.0. New summaries of observations; no source data redistributed.
"""
from argparse import ArgumentParser
from collections import Counter
import csv
from datetime import date, datetime, timedelta
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import isfinite
from pathlib import Path
from statistics import mean, median
from struct import unpack_from, iter_unpack
import sys

P = Path(__file__).resolve().parent
ROOT = P.parents[1]
sys.path.insert(0, str(P.parent / 'water_sampling'))
from source import stream, globals_, recs, rk

START = date(2002,7,16)
BASE = tuple(date(2002,7,d) for d in range(11,16))
T = tuple(START+timedelta(days=d) for d in (*range(11),12,14,16,18))
MODELS = ('B','K','Z','ZK')
NAMES = 'PT GNT RT BUT BKT WT O GY Y P GN R BU BK W'.split()
INTERIOR = range(1,14)
BOOK_SHA = '5eda3afd0fa636ae81dbb04bec9a469ebfc635b5beb573ad344b03c2edd9bb8f'
SCOPE = '4efa030cefe4b5e636f5bb721a206cf0c25ed95d88c5e64b4fc32a48da8b4b80'
LOCK = 'fbd636439ec96fc5ac755272318d292ae62c0cfa79930716aea83274b3a100bc'
FRONTIER = '5022dfc322b6f408513b853755d3f4674e1c3643be9d5334dc21cbdc725570fb'

def sha(path):
    return sha256(path.read_bytes()).hexdigest()

def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def locked_actions(root, derived, require_identical):
    d = root/'depth'
    lock = json.loads((d/'lock.json').read_text(encoding='utf-8'))
    assert lock['protocol']==sha(ROOT/'protocols'/'09_depth.md')
    assert lock['script']==sha(root/'depth.py')
    assert lock['n_outer']==720 and lock['n_all']==120 and lock['missing_actions']==0
    for name,h in lock['files'].items():
        assert sha(d/name)==h, name
    frontier = root/'water_score'/'frontier_daily.csv'
    if require_identical:
        assert sha(d/'lock.json')==LOCK and sha(frontier)==FRONTIER
    primary = [r for r in read(frontier) if r['variant']=='primary' and r['k']=='2']
    def index(rows):
        out = {(date.fromisoformat(r['date']),r['model']):r for r in rows}
        assert len(out)==len(rows)==60 and set(out)==set(product(T,MODELS))
        return out
    ref=index(primary)
    profiles=index(read(d/'dates.csv'))
    members={r['survey'] for r in read(d/'profiles.csv')}
    monitor=[r for r in read(derived/'surveys.csv') if r['type']=='monitor']
    retained=[r for r in monitor if r['survey_id'] in members]
    assert len(monitor)==32 and len(retained)==len(members)==30
    assert {r['survey_id'] for r in monitor}-members=={'t0721_1','t0723_1'}
    assert {date.fromisoformat(r['file_date_from']) for r in retained}==set(T)
    ert={}
    for tag,g in [('archived',monitor),('retained',retained)]:
        timed=[r for r in g if r['header_datetime']]
        ert[tag]=dict(n=len(g),b1_labels=len(timed),days_with_b1=len({r['file_date_from'] for r in timed}))
    actions=index([r for r in read(d/'actions.csv') if r['k']=='2'])
    pairs={}
    for key,a in actions.items():
        data=profiles[key]
        score=[round(float(data['mls_'+n]),8) for n in NAMES[1:-1]]
        # All pairs whose two sorted scores are jointly optimal, at 8 decimals.
        best=sorted(score,reverse=True)[:2]
        optimal=[q for q in combinations(range(13),2)
                 if sorted([score[j] for j in q],reverse=True)==best]
        saved=[tuple(q) for q in json.loads(a['sets'])]
        assert optimal==sorted(saved) and len(saved)==int(a['n_sets'])
        assert ref[key]['policy']==a['policy']
        pairs[key]=[(i+1,j+1) for i,j in saved]  # Interior labels -> 15-column indices.
    return pairs,ref,ert,dict(lock=sha(d/'lock.json'),frontier=sha(frontier),
                          actions=sha(d/'actions.csv'),dates=sha(d/'dates.csv'))

def read_book(path):
    data=path.read_bytes()
    assert sha256(data).hexdigest()==BOOK_SHA
    raw=stream(data); strings,pos=globals_(raw)
    assert 'SpC, in uS/cm'.encode('utf-16-le') in data
    cells={}
    def add(r,c,v):
        if c>20: return
        assert (r,c) not in cells
        if isinstance(v,str):
            assert r<2 or (v=='NaN' and c>=6)
            if v=='NaN': return
            cells[r,c]=v
        else:
            assert isfinite(v)
            cells[r,c]=F(str(v))
    for tag,b in recs(raw,pos):
        if tag not in (6,0x203,0x205,0x27e,0xbd,0xfd): continue
        r,c=unpack_from('<HH',b)
        if tag==0xbd:
            last=unpack_from('<H',b,len(b)-2)[0]
            vals=list(iter_unpack('<H4s',b[4:-2]))
            assert len(vals)==last-c+1
            for j,(_,buf) in enumerate(vals,c): add(r,j,rk(buf))
        elif c<=20:
            if tag==0x27e: add(r,c,rk(b[6:10]))
            elif tag==0xfd: add(r,c,strings[unpack_from('<I',b,6)[0]])
            elif tag in (6,0x203):
                if tag==6: assert (r==0 and c==6) or (c in (4,5) and r>=11)
                add(r,c,unpack_from('<d',b,6)[0])
            else: raise AssertionError((r,c,tag))
    assert max(r for r,c in cells)==232
    assert [cells[1,j] for j in range(21)]=='MO DY HR MIN HOURS DAYS'.split()+NAMES
    z=[cells[0,j] for j in range(6,21)]
    assert z==sorted(set(z)) and [j for j,v in enumerate(z) if 6<=v<=30]==list(INTERIOR)
    assert [z[i] for i in (0,1,13,14)]==[F('5.43'),F('7.26'),F('29.23'),F('31.05')]
    rows={}; zeros=[]
    for r in range(2,233):
        vals=[cells[r,j] for j in range(4)]
        assert all(x.denominator==1 for x in vals)
        stamp=datetime(2002,*map(int,vals))
        x,y=cells.get((r,4)),cells.get((r,5))
        if x is not None:
            assert y is not None and abs(x-y*24)<F('1e-10')
            zeros.append(stamp-timedelta(hours=float(x)))
        elif r==10:
            assert y==0 and stamp==datetime(2002,7,16,6,34)
        else: assert r<10 and y is None
        rows[stamp]=tuple(cells.get((r,j)) for j in range(6,21))
    assert len(rows)==231 and list(rows)==sorted(rows)
    assert len(zeros)==222 and set(zeros)=={datetime(2002,7,16,8,8)}
    return z,rows,zeros

def crosscheck(derived,z,rows):
    labels=read(derived/'water_channels.csv')
    measured=read(derived/'water.csv')
    assert len(measured)==len(rows) and len(labels)==18
    for j,n in enumerate(NAMES):
        c=labels[j]
        assert c['channel']=='mls_'+n and c['source_label']==n and c['source_column']==chr(71+j)
        assert F(c['depth_m'])==z[j] and c['unit']=='uS/cm'
    for i,(obs,(stamp,y)) in enumerate(zip(measured,rows.items()),3):
        assert int(obs['source_row'])==i and datetime.fromisoformat(obs['nominal_datetime'])==stamp
        for j,n in enumerate(NAMES):
            value=obs['mls_'+n]
            assert (F(value) if value else None)==y[j],(stamp,n)
    return len(rows)*15

def profile(rows,dates,complete=False):
    selected=[v for t,v in rows.items() if t.date() in dates and (not complete or None not in v)]
    cols=[[v[j] for v in selected if v[j] is not None] for j in range(15)]
    assert all(cols), 'A port has no observation in the specified period'
    return [median(c) for c in cols],[len(c) for c in cols]

def change(rows,target,b,complete=False):
    v,n=profile(rows,[target],complete)
    signed=[a-c for a,c in zip(v,b)]
    y=[max(F(0),a) for a in signed]
    m13=max(y[1:-1]); m15=max(y)
    assert m15>=m13
    return n,signed,y,m13,m15

def audit(book,derived,sampling,require_identical):
    assert __debug__ and sha(P/'SCOPE.md')==SCOPE
    if sampling: pairs,ref,ert,input_shas=locked_actions(sampling,derived,require_identical)
    z,rows,zeros=read_book(book)
    report=dict(scope_sha256=SCOPE,book_sha256=BOOK_SHA,units='uS/cm',decisions=len(T),
                measurement_rows=len(rows),origin=zeros[0].isoformat(),cached_clock_pairs=len(zeros),
                observed_counts={n:sum(v[j] is not None for v in rows.values()) for j,n in enumerate(NAMES)},
                missing_rows=[dict(time=t.isoformat(timespec='minutes'),
                    ports=[NAMES[j] for j,x in enumerate(v) if x is None]) for t,v in rows.items() if None in v])
    if derived: report['checked_mls_cells']=crosscheck(derived,z,rows)
    if sampling:
        report['decision_files_sha256']=input_shas
        report['monitor_clock_labels']=ert
    base,bn=profile(rows,BASE)
    assert bn==[5]*15 and profile(rows,BASE,True)==(base,bn)
    report['reference_rows_by_date']={str(d):sum(t.date()==d for t in rows) for d in BASE}
    details=[];m13s=[];m15s=[];deltas=[];matched=[];excluded={i:[] for i in [0,14]}
    loss={m:[] for m in MODELS}; all_errors=[]
    for day in T:
        target=day+timedelta(days=1)
        n,signed,y,m13,m15=change(rows,target,base)
        cn,_,cy,c13,c15=change(rows,target,base,True)
        assert len(set(n[:-1]))==1 and n[-1]==min(n)==min(cn)==max(cn)
        assert cy[-1]==y[-1] and (n[0]!=n[-1] or cy==y)
        delta=m15-m13
        m13s.append(m13);m15s.append(m15);deltas.append(delta);matched.append(c15-c13)
        rec=dict(decision=day,target=target,n_per_PT_and_interior=n[0],n_W=n[-1],
                 best13=float(m13),best15=float(m15),delta=float(delta),
                 best15_names=';'.join(nm for nm,x in zip(NAMES,y) if x==m15),
                 matched_n=cn[0],matched_best13=float(c13),matched_best15=float(c15),matched_delta=float(c15-c13))
        for i in excluded:
            name=NAMES[i]
            excluded[i].append(signed[i])
            rec[name+'_signed']=float(signed[i])
            rec[name+'_only_delta']=float(max(m13,y[i])-m13)
        if sampling:
            for m in MODELS:
                key=day,m
                u=mean(max(y[i],y[j]) for i,j in pairs[key])
                r13,r15=m13-u,m15-u
                assert r15-r13==delta and r13>=0
                refrow=ref[key]
                assert refrow['target']==str(target)
                for f,x in [('oracle',m13),('regret',r13),('utility',u)]:
                    err=abs(float(refrow[f])-float(x)); all_errors.append(err)
                    assert err<1e-10, (key,f,err)
                loss[m].append((r13,r15))
            for a,b in combinations(MODELS,2):
                assert loss[a][-1][0]-loss[b][-1][0]==loss[a][-1][1]-loss[b][-1][1]
        details.append(rec)
    report.update(mean_best13=float(mean(m13s)),mean_best15=float(mean(m15s)),
        mean_increment=float(mean(deltas)),max_increment=float(max(deltas)),
        days_strictly_larger=sum(d>0 for d in deltas),days_positive_tie_for_best15=sum(
            len(r['best15_names'].split(';'))>1 and r['best15']>0 for r in details),
        target_port_count_range=[min(r['n_W'] for r in details),max(r['n_per_PT_and_interior'] for r in details)],
        target_rows=sum(r['n_per_PT_and_interior'] for r in details),complete_target_rows=sum(r['n_W'] for r in details),
        matched_clock=dict(mean_increment=float(mean(matched)),max_increment=float(max(matched)),
            days_strictly_larger=sum(d>0 for d in matched),
            changed_best13_dates=[str(r['target']) for r in details if r['matched_best13']!=r['best13']]))
    report['outside']={}
    for i,values in excluded.items():
        gaps=[mx-max(F(0),v) for mx,v in zip(m13s,values)];name=NAMES[i]
        pre=[v[i] for t,v in rows.items() if t<zeros[0] and v[i] is not None]
        refs=[v[i] for t,v in rows.items() if t.date() in BASE and v[i] is not None]
        post=[t for t,v in rows.items() if t>=zeros[0] and v[i] is not None]
        intervals=[(b-a).total_seconds()/60 for a,b in zip(post,post[1:])]
        report['outside'][name]=dict(depth_m=float(z[i]),reference_median=float(base[i]),
            reference_first_last=[float(refs[0]),float(refs[-1])],last_pre_origin=float(pre[-1]),
            post_origin_interval_minutes_min_median_max=[min(intervals),median(intervals),max(intervals)],
            post_origin_intervals_equal_120_min=intervals.count(120),n_post_origin=len(post),
            signed_min=float(min(values)),signed_max=float(max(values)),signed_positive_dates=sum(x>0 for x in values),
            equal_to_best13=sum(x==0 for x in gaps),above_best13=sum(x<0 for x in gaps),
            best15_dates=[str(r['target']) for r in details if name in r['best15_names'].split(';')],
            mean_increment_when_added_alone=float(mean(max(F(0),-v) for v in gaps)),
            minimum_best13_minus_port=float(min(gaps)),
            minimum_gap_dates=[str(r['target']) for r,g in zip(details,gaps) if g==min(gaps)])
    if sampling:
        report['shortfall']={}
        for m,rr in loss.items():
            r13,r15=map(mean,zip(*rr))
            report['shortfall'][m]=dict(mean_13=float(r13),mean_15=float(r15),exact_13=str(r13),exact_15=str(r15))
        g=[k[0]-z[0] for k,z in zip(loss['K'],loss['Z'])]
        report['K_minus_Z']=dict(mean=float(mean(g)),exact_mean=str(mean(g)),
                                 positive_zero_negative=[sum((x>0)-(x<0)==s for x in g) for s in (1,0,-1)])
        report['daily_exact_checks']=dict(shared_increment=4*len(T),all_pairwise_invariants=6*len(T),
                                        primary_fields=len(all_errors),max_gap_primary=max(all_errors))
    return report,details

if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--book',type=Path,default=ROOT/'external_na'/'raw'/'MLSdata2002.xls')
    p.add_argument('--derived',type=Path,default=ROOT/'external_na'/'derived')
    p.add_argument('--sampling',type=Path,default=ROOT/'sampling')
    p.add_argument('--water-only',action='store_true',help='Only calculate the model-independent comparator change, from the workbook.')
    p.add_argument('--original-bytes',action='store_true',help='Also require original local output file hashes.')
    p.add_argument('--output',type=Path,default=P)
    a=p.parse_args()
    assert not (a.original_bytes and a.water_only)
    result,table=audit(a.book,None if a.water_only else a.derived,None if a.water_only else a.sampling,a.original_bytes)
    a.output.mkdir(exist_ok=True,parents=True)
    prefix='water_' if a.water_only else ''
    with (a.output/(prefix+'daily.csv')).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(table[0]),lineterminator='\n')
        w.writeheader();w.writerows(table)
    body=json.dumps(result,indent=2,allow_nan=False)+'\n'
    (a.output/(prefix+'report.json')).write_text(body,encoding='utf-8',newline='\n')
    print(body,end='')
