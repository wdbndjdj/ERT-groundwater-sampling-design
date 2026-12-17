"""Sensitivity of Cape Cod decisions to reciprocity in the two files actually used.
Run after the numerical reproduction. Requires NumPy and SciPy. No network.
"""
import os,sys,argparse,json,csv,hashlib,itertools,statistics,datetime as dt
from pathlib import Path
for label in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[label]='1'
import numpy as np
from scipy.linalg import block_diag
from fractions import Fraction as F
ap=argparse.ArgumentParser()
ap.add_argument('--q1',type=Path,required=True,help='Replayed study/q1')
ap.add_argument('--out',type=Path,required=True)
args=ap.parse_args(); base=args.q1.resolve(); out=args.out.resolve()
sys.path.insert(0,str(base/'sampling'))
import rank
from depth import screens,EDGES,I,INTERVAL,solve_huber,SmoothComparison,split,to_mls,EMPTY,keysets
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(f,rows):
    with (out/f).open('w',encoding='utf8',newline='') as st:
        w=csv.DictWriter(st,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def require(t,label):
    if not t: raise ValueError(label)
out.mkdir(parents=True,exist_ok=False)
p,cases=rank.make_cases()
geom=read(rank.DATA/'geometry.csv'); raw=read(rank.DATA/'resistance.csv')
a=np.array([i for i,r in enumerate(geom) if i+1<int(r['reciprocal_row_id'])])
b=np.array([int(geom[i]['reciprocal_row_id'])-1 for i in a])
require(len(a)==3600 and np.array_equal(np.sort(np.r_[a,b]),np.arange(7200)),'reciprocal coverage')
for j,k in zip(a,b):
    require(int(geom[k]['reciprocal_row_id'])==j+1 and p.K[j]==p.K[k] and all(geom[j][c]==geom[k][d] for c,d in zip('ABMN','MNAB')),'reciprocal pairs')
def quality(col):
    y=np.array([float(row[col]) for row in raw])
    den=np.abs(y[a])+np.abs(y[b])
    err=np.divide(2*np.abs(y[a]-y[b]),den,out=np.full(len(a),np.inf),where=(den>0)&np.isfinite(den))
    q=np.zeros(len(p.q));np.maximum.at(q,p.K[a],err)
    return q
ref=quality(rank.BG)
half=np.mean(INTERVAL)
A,u=screens(EDGES,np.array([I]),(INTERVAL[0],half),1.25,.45)
B,v=screens(EDGES,np.array([I]),(half,INTERVAL[1]),1.25,.45)
K=np.column_stack([p.U,p.G[:,-1]]); Z=np.column_stack([A,B[:,1]])
models=dict(B=p.U,K=K,Z=Z,ZK=np.column_stack([Z,u,v]))
original={(r['survey'],r['model']):r for r in read(base/'sampling/depth/profiles.csv')}
foldref={(r['survey'],int(r['fold']),r['model']):r for r in read(base/'sampling/depth/folds.csv')}
profiles=[];errors=[];audit=[];masks=[];dev=0.;grad=0.
for name,date,base_mask,y in cases:
    metric=np.maximum(ref,quality(name))
    for cond,mask in [('primary',base_mask),('R5',base_mask&(metric<=.05))]:
        if cond=='R5':masks.append(mask)
        cross=mask&(p.w.min(1)!=p.w.max(1))
        audit.append(dict(survey=name,date=date,rule=cond,all=int(mask.sum()),cross=int(cross.sum()),removed=int((base_mask&~mask).sum())))
        solver=SmoothComparison(p.S,p.H,K,p.q,eligible=mask,order=p.order,n_electrodes=96)
        for fold,(tr,te) in enumerate(list(split(p,mask))+[(np.flatnonzero(mask),EMPTY)],1):
            N,M,P=solver._nuisance(tr,te)
            for model,U in models.items():
                H=block_diag(U.T@p.H@U/64.,P)
                coeff,diag=solve_huber(np.column_stack([p.S[tr]@U,N]),y[tr],H,solver.p)
                grad=max(grad,float(diag['relative_gradient']))
                field=U@coeff[:U.shape[1]]
                index=dict(survey=name,date=date,rule=cond,model=model)
                if fold<7:
                    pred=p.S[te]@field+M@coeff[U.shape[1]:]
                    md=float(np.median(abs(pred-y[te])))
                    errors.append(dict(**index,fold=fold,ntest=len(te),mdae=md))
                    if cond=='primary':dev=max(dev,abs(md-float(foldref[name,fold,model]['mdae'])))
                else:
                    z=to_mls(p,field)
                    profiles.append(dict(**index,**dict(zip(p.names,z))))
                    if cond=='primary':dev=max(dev,float(np.max(abs(z-[float(original[name,model][l]) for l in p.names]))))
    print(name,'eligible',audit[-2]['all'],audit[-1]['all'],flush=True)
require(dev<1e-9 and grad<1e-8,'fit health')
shared=int(np.logical_and.reduce(masks).sum())
require(shared==2620,'joint R5 mask differs from original')
write('eligibility.csv',audit);write('folds.csv',errors);write('profiles.csv',profiles)
dates=sorted({r['date'] for r in profiles});actions=[];rankings={}
for date,cond,m in itertools.product(dates,['primary','R5'],models):
    vals=[r for r in profiles if (r['date'],r['rule'],r['model'])==(date,cond,m)]
    z=np.mean([[r[l] for l in p.names] for r in vals],axis=0)
    sets=keysets(z,2)
    errs=[r['mdae'] for r in errors if (r['date'],r['rule'],r['model'])==(date,cond,m)]
    require(len(errs)==6*len(vals),'fold count')
    rankings[date,cond,m]=sets
    actions.append(dict(date=date,rule=cond,model=m,n_surveys=len(vals),mdae=np.mean(errs),sets=json.dumps(sets,separators=(',',':'))))
write('actions.csv',actions)
lock={k:sha(out/k) for k in ('actions.csv','eligibility.csv','folds.csv','profiles.csv')}
(out/'electrical.json').write_text(json.dumps(lock,indent=2)+'\n',encoding='utf8')
require(all(sha(out/k)==v for k,v in lock.items()),'unsealed choices')
# Water scoring first enters after the electrical files are sealed.
data=read(rank.DATA/'water.csv')
def med(l,d1,d2):
    z=[F(r[l]) for r in data if r[l] and d1<=r['nominal_datetime'][:10]<=d2]
    require(len(z)>=5,'incomplete water support')
    return statistics.median(z)
baseline=[med(l,'2002-07-11','2002-07-15') for l in p.names]
daily=[];summary=[]
for date in dates:
    t=(dt.date.fromisoformat(date)+dt.timedelta(days=1)).isoformat()
    water=[max(F(0),med(l,t,t)-b0) for l,b0 in zip(p.names,baseline)]
    def short(sets):
        return max(water)-sum(max(water[j] for j in a0) for a0 in sets)/len(sets)
    fixed=((2,3),)
    for cond,m in itertools.product(['primary','R5'],models):
        s=rankings[date,cond,m]
        daily.append(dict(date=date,target=t,rule=cond,model=m,changed=int(s!=rankings[date,'primary',m]),
                          equal_to_upper=int(s==fixed),shortfall=short(s),upper_shortfall=short(fixed)))
write('daily.csv',daily)
for cond,m in itertools.product(['primary','R5'],models):
    g=[r for r in daily if r['rule']==cond and r['model']==m]
    loss=sum(r['shortfall'] for r in g)/15
    summary.append(dict(rule=cond,model=m,surveys=len(cases),dates=len(g),
        min_eligible=min(r['all'] for r in audit if r['rule']==cond),max_eligible=max(r['all'] for r in audit if r['rule']==cond),
        changed=sum(r['changed'] for r in g),same_upper=sum(r['equal_to_upper'] for r in g),
        same_upper_loss=sum(r['shortfall']==r['upper_shortfall'] for r in g),
        mean_mdae=statistics.mean(r['mdae'] for r in actions if r['rule']==cond and r['model']==m),
        shortfall_exact=str(loss),shortfall=float(loss)))
write('summary.csv',summary)
report=dict(surveys=len(cases),decisions=len(dates),shared_mask=shared,nfold=len(errors),nrefit=len(profiles),
    max_relative_gradient=grad,max_deviation_from_original=dev,
    inputs={str(k.relative_to(base).as_posix()):sha(k) for k in [rank.DATA/'geometry.csv',rank.DATA/'resistance.csv',rank.DATA/'water.csv',base/'sampling/rank.py',base/'sampling/depth.py',base/'cape/operators/primary.npz']},
    computed={k.name:sha(k) for k in sorted(out.glob('*.csv'))})
(out/'audit.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
print((out/'summary.csv').read_text('utf8'))
print('PASS',len(errors),'fold fits,',len(profiles),'all-contact fits, max ref deviation',dev,'max relative gradient',grad)
