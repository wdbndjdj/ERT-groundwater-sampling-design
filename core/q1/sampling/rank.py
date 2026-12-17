"""Replay a fixed-budget multilevel-sampling decision, electrical stage only.
No water outcomes, other-day quality masks or stored model scores are read.
"""
from __future__ import annotations
import sys,os,datetime as dt,hashlib,argparse,json,csv,itertools
from types import SimpleNamespace as NS
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path[:0]=[str(ROOT/'cape'),str(ROOT/'baselines')]
from cape_data import geometry,design,DATA,EDGES,I,INTERVAL,PAIRS
from common import fit_many,check,read,table,report,guard
from smooth_transfer import SmoothComparison
import numpy as np
OUT=HERE/'electrical'
EMPTY=np.array([],dtype=np.int64)
ZERO=dt.date(2002,7,16)
BG='bg0711_0715'
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def ports():
    a=[k for k in read(DATA/'water_channels.csv') if k['channel'].startswith('mls_') and 6<=float(k['depth_m'])<30]
    z=np.array([float(k['depth_m']) for k in a])
    check(len(a)==13 and np.all(np.diff(z)>0) and (z[0],z[-1])==(7.26,29.23),'port geometry')
    return [k['channel'] for k in a],z
def setup():
    xyz,q,R,K=geometry()
    with np.load(ROOT/'cape/operators/primary.npz') as ds:
        ok=ds['ok'];geo=ds['g']
        check(np.array_equal(q,ds['q']) and np.array_equal(xyz,ds['xyz']),'electrical geometry')
    direction=np.array([int(r['direction']) for r in R]);pol=np.array([int(r['polarity']) for r in R])
    mult=np.bincount(K,minlength=len(q))
    order=[]
    for a in (1,-1):
        b=direction==a
        check(np.array_equal(np.bincount(K[b])*2,mult),'reciprocal directions')
        ix=(np.arange(len(b))+1)[b]
        order.append(np.bincount(K[b],weights=ix)*2/mult)
    x,v=2*(np.sort(order,axis=0)-1)/(len(R)-1)-1
    O=np.column_stack([x,v,x*x,v*v,x*v])
    w=q//24
    p=NS(q=q,order=O,xyz=xyz,w=w,ok=ok,geok=geo[K],mult=mult,pol=pol,K=K)
    d,S,H,U,G,mask=design(p)
    p.d=d;p.S=S;p.H=H;p.U=U;p.G=G
    check(np.array_equal(mask,ok),'geometry filter')
    p.names,p.z=ports()
    p.layer=np.searchsorted(EDGES[2],p.z,side='right')-1
    check(EDGES[0][4]==7 and EDGES[1][3]==5 and len(set(p.layer))==6,'multilevel support')
    p.vertical=to_mls(p,U[:,1])
    check(np.allclose(to_mls(p,U[:,0]),1),'unit mode')
    check(np.linalg.matrix_rank(np.column_stack([p.vertical,np.ones(13)]))==2,'rank')
    for u in G.T:
        z=to_mls(p,u);a=np.dot(z,p.vertical)/np.dot(p.vertical,p.vertical)
        check(np.max(abs(z-a*p.vertical))<1e-12,'template does not factorize')
    return p
def to_mls(p,field):
    cells=field[:-1].reshape(8,6,6)
    return cells[3:5,2:4,:].mean(axis=(0,1))[p.layer]
def observations(p,rows,name):
    # Fail on any incorrect index. Only two named columns are accessed in this loop.
    check(len(rows)==7200 and all(int(r['row_id'])==i for i,r in enumerate(rows,1)),'row order')
    def log(column):
        R=np.array([float(r[column]) for r in rows])*p.pol
        valid=np.isfinite(R)&(R*p.geok>0.)
        good=(np.bincount(p.K,weights=valid.astype(float))==p.mult)&p.ok
        out=np.zeros_like(R);out[valid]=100*np.log(np.abs(R[valid]))
        return good,np.bincount(p.K,weights=out)/p.mult
    a,x=log(BG);b,v=log(name)
    use=a&b
    return use,np.where(use,v-x,np.nan)
def make_cases():
    p=setup()
    keys=read(DATA/'surveys.csv')
    R=read(DATA/'resistance.csv')
    cases=[]
    for r in keys:
        if r['type']!='monitor' or int(r['n_sign_mismatch'])>72 or r['equal_blocks']:continue
        name=r['survey_id'];date=r['file_date_from']
        check(date==r['file_date_to'],'multiple dates')
        use,y=observations(p,R,name)
        # Repeat from a truncated two-survey copy, including no later quality/response information.
        reduced=[{k:r[k] for k in ('row_id',BG,name)} for r in R]
        ok2,y2=observations(p,reduced,name)
        check(np.array_equal(use,ok2) and np.array_equal(y,y2,equal_nan=True),'day isolation')
        cases.append((name,date,ok2,y2))
    check(len(cases)==30 and len({v[1] for v in cases})==15,'monitor count')
    return p,cases
def split(p,mask):
    seen=np.zeros(len(p.q),int)
    for a,b in PAIRS:
        tr=np.flatnonzero(mask&~np.isin(p.w,(a,b)).any(axis=1))
        va=np.flatnonzero(mask&(p.w.min(1)==a)&(p.w.max(1)==b))
        guard(p.q,tr,va);seen[va]+=1
        yield tr,va
    check(np.array_equal(seen,mask&(p.w.min(1)!=p.w.max(1))),'cross-hole coverage')
def direction(p,z):
    A=np.column_stack([np.ones(len(z)),p.vertical])
    beta=np.linalg.lstsq(A,z,rcond=None)[0]
    err=float(np.max(abs(z-A@beta)))
    check(err<1.e-9,'different vertical order')
    sign=int(np.sign(beta[1])) if abs(beta[1])>=1.e-10 else 0
    ind=np.sign(np.subtract.outer(np.round(z,8),np.round(z,8)))
    ref=sign*np.sign(np.subtract.outer(np.round(p.vertical,8),np.round(p.vertical,8)))
    inversions=int(np.sum((ind*ref)<0))
    check(inversions==0,'order mismatch')
    return sign,err,int(np.sum(ind!=ref)//2)
def execute(inp):
    name,date,mask,y=inp
    p=P
    solver=SmoothComparison(p.S,p.H,np.column_stack([p.U,p.G[:,-1]]),p.q,eligible=mask,order=p.order,n_electrodes=96)
    options={family:solver.p.grid+(() if family=='smooth' else (np.inf,)) for family in solver.families}
    tests={(f,l):[] for f in options for l in options[f]}
    trials=[];maxerr=0.;updates=0
    for tr,va in split(p,mask):
        pred,_,rel,it=fit_many(p.d,tr,va,y[tr],range(len(p.d.alt)))
        maxerr=max(rel,maxerr);updates=max(updates,it)
        trials.append(np.median(abs(pred-y[va,None]),axis=0))
        nz=solver._nuisance(tr,va)
        for (f,l),losses in tests.items():
            pred,_,diag=solver._fit(tr,va,y[tr],nz,f,l)
            maxerr=max(maxerr,diag['relative_gradient']);updates=max(updates,diag['iterations'])
            losses.append(float(np.median(abs(pred-y[va]))))
    scores=np.mean(trials,axis=0)
    selected=np.flatnonzero(scores<=scores.min()+1e-10)
    lambdas={}
    for f in options:
        vals={l:np.mean(tests[f,l]) for l in options[f]}
        lambdas[f]=max(l for l,a in vals.items() if a<=min(vals.values())+1e-10)
    # Refit the winner(s) to all currently available contacts. No electrical test claim.
    tr=np.flatnonzero(mask)
    nz=solver._nuisance(tr,EMPTY)
    fits={'B':('background',np.inf),'K':('informed',np.inf),
          'smooth':('smooth',lambdas['smooth']),'background':('background',lambdas['background']),
          'informed':('informed',lambdas['informed']),'matched':('informed',lambdas['background'])}
    readings={}
    for m,(f,l) in fits.items():
        _,field,diag=solver._fit(tr,EMPTY,y[tr],nz,f,l)
        maxerr=max(maxerr,diag['relative_gradient']);updates=max(updates,diag['iterations'])
        readings[m]=to_mls(p,field)
    z=[]
    for j in selected:
        free=SmoothComparison(p.S,p.H,np.column_stack([p.U,p.G[:,j]]),p.q,eligible=mask,order=p.order,n_electrodes=96)
        _,field,diag=free._fit(tr,EMPTY,y[tr],nz,'informed',np.inf)
        maxerr=max(maxerr,diag['relative_gradient']);updates=max(updates,diag['iterations'])
        z.append(to_mls(p,field))
    readings['F']=np.mean(z,axis=0)
    check(maxerr<1e-8 and np.isfinite(list(readings.values())).all(),'fit health')
    out=dict(survey=name,date=date,eligible=len(tr),n_locations_tied=len(selected),selected='|'.join(str(i) for i in selected),
             **lambdas,max_relative_gradient=maxerr,max_iterations=updates)
    profiles=[dict(survey=name,date=date,model=m,**dict(zip(p.names,q))) for m,q in readings.items()]
    return out,profiles
def init():
    global P
    P=setup()
def run(workers):
    p,cases=make_cases()
    table(OUT/'geometry.csv',[dict(channel=n,depth_m=z,layer=int(layer),vertical=v) for n,z,layer,v in zip(p.names,p.z,p.layer,p.vertical)])
    fits=[];profiles=[]
    with ProcessPoolExecutor(workers,initializer=init) as pool:
        for out,rows in pool.map(execute,cases):
            fits.append(out);profiles.extend(rows);print(out['survey'],out['eligible'],flush=True)
    table(OUT/'fit.csv',fits);table(OUT/'profiles.csv',profiles)
    dates=[];ranks=[]
    for k,m in itertools.product(sorted(set(r['date'] for r in profiles)),sorted(set(r['model'] for r in profiles))):
        val=[r for r in profiles if r['model']==m and r['date']==k]
        z=np.mean([[r[n] for n in p.names] for r in val],axis=0)
        day=(dt.date.fromisoformat(k)-ZERO).days
        dates.append(dict(date=k,day=day,model=m,n_surveys=len(val),**dict(zip(p.names,z))))
        if m in ('B','K','F'):
            sign,err,ties=direction(p,z)
            ranks.append(dict(date=k,day=day,model=m,sign=sign,error=err,order_differences=ties))
    check(len(dates)==105 and len(ranks)==45,'rank coverage')
    table(OUT/'dates.csv',dates);table(OUT/'rank.csv',ranks)
    audit=dict(eligibility='reference and single survey only',n_days=15,n_surveys=30,n_models=7,
        cross_fits=len(cases)*6*(117+32),n_refits=sum(6+r['n_locations_tied'] for r in fits),
        vertical_max_error=max(r['error'] for r in ranks),ranking_differences=sum(r['order_differences'] for r in ranks),
        protocol={n:sha(ROOT/'protocols'/n) for n in ('07_sampling.md','08_vertical.md')},
        date_truncation_checks=len(cases),script=sha(Path(__file__)),files={f:sha(OUT/f) for f in ('dates.csv','fit.csv','profiles.csv','rank.csv','geometry.csv')})
    report(OUT/'lock.json',audit)
    print(json.dumps(audit),flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=2)
    run(parser.parse_args().workers)
