"""Conditional reading of the R3 archive. Not a reconstruction of the historical code.
Separate rank (no water observations) and score (frozen choices only).
Reads HydroShare 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1; CC BY-NC 4.0.
"""
from __future__ import annotations
from argparse import ArgumentParser
from datetime import date
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile
import re,sys,json,csv
import numpy as np
HERE=Path(__file__).resolve().parent
DEPTHS=[7.26,9.09,10.85,12.77,14.61,16.43,18.28,20.12,21.94,23.78,25.61,27.46,29.23]
PAIRS=list(combinations(range(13),2))
NAMES=('date','subset','balanced','interpolate','reverse_z','reverse_sign','both_reversed')

def need(q,why):
    if not q: raise RuntimeError(str(why))

def check(path,digest):
    need(sha256(path.read_bytes()).hexdigest()==digest,'unverified source '+path.name)

def calendar():
    p=HERE/'by_date.csv'
    check(p,'0af170d6c3f4aabc9a9844aec3b8d48492a7bf07e271d1b5f630ee633639ac83')
    with p.open(encoding='utf-8-sig',newline='') as f:
        m=[x for x in csv.DictReader(f) if x['next_calendar_date']]
    days=[date.fromisoformat(r['date']) for r in m]
    need(len(days)==15 and days==sorted(set(days)),'calendar not strictly increasing')
    need(all((date.fromisoformat(r['next_calendar_date'])-d).days==1 for r,d in zip(m,days,strict=True)),'target timing')
    return m

def make(raw):
    m=calendar()
    geo=raw/'geometry.zip'
    r3=raw/'R3_inversions.zip'
    check(geo,'a23b25619de964e72ebbe95359b1d8048117ac86223a5f57721f75b3394c217c')
    check(r3,'f87370e1abd4b21dff9fcb5d849b815df484ce0cb6a899dbbad98ff4d9ab980d')
    with ZipFile(geo) as z:
        lines=z.read('nodeloc.txt').decode('ascii').splitlines()[1:]
        x,y,d=(np.array([float(q) for q in v if q.strip()]) for v in zip(*(l.split('\t') for l in lines),strict=True))
    need(tuple(map(len,(x,y,d)))==(51,43,72) and x[25]==7 and y[21]==5,'mesh')
    iz=np.searchsorted(d,DEPTHS)-1
    need(all(d[i]<v<d[i+1] for i,v in zip(iz,DEPTHS,strict=True)),'port lies on edge')
    centres=(d[1:]+d[:-1])/2
    fields={}
    with ZipFile(r3) as z:
        for fn in z.namelist():
            if re.fullmatch(r'R3_inversions/\d{6}(?:_\d+)?\.res',fn):
                b=np.fromstring(z.read(fn).decode('ascii'),sep=' ').reshape(50,42,71)
                need(np.all(np.isfinite(b)) and b.min()>0,'nonpositive array')
                v=b[24:26,20:22,:]
                need(np.all(v==v[0,0]),'central horizontal contrast')
                fields[Path(fn).name]=v.copy()
    need(len(fields)==40,'archive count')
    base=fields['020715.res']
    result={}
    for h in NAMES:
        rows=[]
        for r in m:
            if h=='balanced' and r['balanced_day']!='1': continue
            day=date.fromisoformat(r['date'])
            dated=sorted(k for k in fields if k.startswith(day.strftime('%y%m%d')))
            need(set(dated)==set(r['R3_full'].split(';')),'inventory differs')
            files=sorted(r['date_subset'].split(';')) if h in ('subset','balanced') else dated
            need(bool(files) and len(set(files))==len(files) and set(files)<=set(dated),'invalid or duplicate dates')
            z=np.mean([100*np.log(base/fields[k]) for k in files],axis=(0,1,2))
            if h in ('reverse_z','both_reversed'): z=z[::-1]
            if h in ('reverse_sign','both_reversed'): z=-z
            values=np.interp(DEPTHS,centres,z) if h=='interpolate' else z[iz]
            score=[round(float(v),8) for v in values]
            lead=sorted(score,reverse=True)[:2]
            actions=[[i,j] for i,j in PAIRS if sorted([score[i],score[j]],reverse=True)==lead]
            need(len(actions)>0,'no choices')
            rows.append(dict(day=r['date'],target=r['next_calendar_date'],n=len(files),actions=actions))
        need((len(rows),sum(r['n'] for r in rows))==((8,18) if h=='balanced' else (15,26 if h=='subset' else 30)),'support')
        result[h]=rows
    return (json.dumps(result,indent=1,sort_keys=True)+'\n').encode('ascii')

def score(study,blob):
    sys.path.insert(0,str((study/'thresholds').resolve()))
    import cape,envelope,robust
    need([float(r['depth_m']) for r in cape.rows('sampling/electrical/geometry.csv')]==DEPTHS,'port map')
    old=cape.panels()['cape_4_block']
    allobs={date_iso:(y,a) for who,date_iso,w,y,a in old}
    need(len(old)==len(allobs)==15 and list(allobs)==[r['next_calendar_date'] for r in calendar()],'primary target mismatch')
    need(all(acts['upper']=={(2,3):F(1)} for y,acts in allobs.values()),'upper pair not fixed')
    report=[]
    for h,rows in json.loads(blob).items():
        records=[]
        v0=None; n=len(rows)
        for r in rows:
            d=r['target']
            need((date.fromisoformat(d)-date.fromisoformat(r['day'])).days==1,'timing')
            obs,other=allobs[d]
            a=cape.equiprobable(tuple(p) for p in r['actions'])
            if v0 is None:v0=a
            records.append(('MLS',d,F(1,n),obs,{'archive':a,'first':v0,'upper':other['upper'],
                          'K':other['K'],'Z':other['Z'],'persistence':other['persistence']}))
        ss,cap,hits,pairs,sites,common,split=envelope.tables(records)
        best=min(envelope.integral(cap,ss)-envelope.integral(v,ss) for v in common[0])
        cert,env=envelope.game(hits['archive'],common)
        dates=[x[1] for x in records]
        delta=cert['D']
        gd=F(0)
        if delta:
            G,k=robust.daily(records,ss,pairs,'archive')
            info=robust.solve(G,k,pairs,dates,ss,'archive','any',1)
            robust.verify_case(records,ss,pairs,dates,info)
            gd=F(info['exact_D'])
        losses={k:envelope.integral(cap,ss)-envelope.integral(v,ss) for k,v in hits.items()}
        need(0<=gd<=delta<=1 and all(v>=0 for v in losses.values()),'range')
        report.append(dict(setting=h,dates=n,files=sum(r['n'] for r in rows),
            distinct_laws=len({str(r['actions']) for r in rows}),
            not_first=sum(r['actions']!=rows[0]['actions'] for r in rows),
            ties=sum(len(r['actions'])>1 for r in rows),
            **{k:format(float(v),'.9f') for k,v in losses.items()},
            best_fixed=format(float(best),'.9f'),pure_dominators=cert['dominating'],
            Gamma=delta,Gamma_omit_one=gd))
    return report

def main():
    p=ArgumentParser(description=__doc__);p.add_argument('mode',choices=['rank','score','check'])
    p.add_argument('raw',type=Path,help='directory containing geometry.zip and R3_inversions.zip')
    p.add_argument('local',type=Path,help='private output directory, not the numerical package')
    p.add_argument('--study',type=Path,help='completed run/study/q1, needed to score or check')
    a=p.parse_args()
    if a.mode!='rank': need(a.study and a.study.is_dir(),'missing --study')
    blob=make(a.raw)
    fp=a.local/'archive_actions.json'
    if a.mode=='rank':
        a.local.mkdir(exist_ok=False,parents=True)
        fp.write_bytes(blob)
    need(fp.read_bytes()==blob,'choices are not frozen')
    receipt=sha256(blob).hexdigest()
    print('Rank SHA256',receipt)
    if a.mode=='rank':
        print('No water data read.'); return
    report=score(a.study,blob)
    out=a.local/'archive_summary.csv'
    if a.mode=='score':
        with out.open('x',encoding='utf8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(report[0]),lineterminator='\n')
            w.writeheader();w.writerows(report)
    with out.open(encoding='utf8',newline='') as f:
        need(list(csv.DictReader(f))==[{k:str(v) for k,v in x.items()} for x in report],'reference')
    print(out.read_text(encoding='utf8').strip())
    print('PASS: conditional image readout, not an independent field replication.')
if __name__=='__main__': main()
