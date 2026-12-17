"""Nested electrode-disjoint location challenge. A location is never chosen on test scores."""
from __future__ import annotations
import os,sys,hashlib,csv,json
from pathlib import Path
from dataclasses import dataclass
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1]
PREVIOUS=ROOT.parent/'ert_stage2'
sys.path.insert(0,str(PREVIOUS))
import numpy as np
from scipy.linalg import helmert,block_diag
from wet_controls import huber
from ertstudy import scores

def check(test,msg):
    if not test:raise ValueError(msg)
def digest(idx):
    return hashlib.sha256(np.ascontiguousarray(idx,dtype='<i8').tobytes()).hexdigest()
def table(file,data):
    file=Path(file);file.parent.mkdir(parents=True,exist_ok=True)
    it=iter(data);first=next(it)
    with file.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(first),lineterminator='\n')
        w.writeheader();w.writerow(first);w.writerows(it)
    with file.open('r',encoding='utf8',newline='') as f:
        x=next(csv.DictReader(f));check(list(first)==list(x),'table columns')
def read(file):
    with Path(file).open('r',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def report(file,d):
    file=Path(file);file.parent.mkdir(parents=True,exist_ok=True)
    file.write_text(json.dumps(d,indent=2,allow_nan=False,default=lambda x:x.tolist())+'\n',encoding='utf8')
def purge(q,available,test):
    check(np.all(available[test]),'test outside availability')
    banned=np.unique(q[test])
    return available & ~np.isin(q,banned).any(axis=1)
def guard(q,tr,te):
    check(min(len(tr),len(te))>0,'empty split')
    check(len(np.intersect1d(q[tr],q[te]))==0,'shared electrodes')
    check(len(set(tr))==len(tr) and len(set(te))==len(te),'duplicate indices')
def splits(q,fold,k,valid):
    full=np.ones(len(q),bool); ids=np.unique(fold)
    train_geo=purge(q,full,fold==k)
    tr=np.flatnonzero(valid&train_geo);te=np.flatnonzero(valid&(fold==k))
    guard(q,tr,te); seen=np.zeros(len(q),int)
    inside=[]
    for j in ids:
        if j==k:continue
        v=train_geo&(fold==j)
        tg=purge(q,train_geo,v)
        inn=np.flatnonzero(tg&valid);val=np.flatnonzero(v&valid);seen[val]+=1
        guard(q,inn,val);inside.append((int(j),inn,val))
    check(np.array_equal(seen,(train_geo&valid).astype(int)),'inner coverage')
    return tr,te,inside
def features(q,order,tr,te,order_prec=3.,gain_prec=1.2):
    active=np.unique(q[tr]);n=len(active)
    raw=np.zeros((len(q),int(q.max())+1))
    raw[np.arange(len(q))[:,None],q]=.25
    E=raw[:,active]@helmert(n).T
    check(not np.any(E[te]),'gain on held-out electrodes')
    O=order-order[tr].mean(0)
    return np.column_stack((O,E)),block_diag(order_prec*np.eye(O.shape[1]),gain_prec*np.eye(n-1))
@dataclass
class Design:
    q:np.ndarray       # integer (n,4)
    order:np.ndarray   # acquisition covariates (n,k), no intercept
    x:np.ndarray       # shared background
    z:np.ndarray       # local signatures, independent centre appended LAST
    p:np.ndarray       # precision of common background
    cross:np.ndarray   # precision cross terms, b x (ntrial+1)
    diag:np.ndarray    # local precision
    alt:np.ndarray     # unsigned grid coordinates (not a probability law)
    known:np.ndarray
    same:np.ndarray    # optional fixed-depth group of grid, boolean
    def validate(self):
        b=self.x.shape[1];n=len(self.q);a=len(self.alt)
        check(self.q.shape==(n,4) and self.x.shape[0]==n and self.order.shape[0]==n,'geometry shape')
        check(self.z.shape==(n,a+1) and self.cross.shape==(b,a+1),'trial shape')
        check(self.diag.shape==(a+1,) and self.p.shape==(b,b),'precision shape')
        check(self.same.shape==(a,) and self.same.any() and a>=10,'group shape')
        check(np.min(self.diag-(self.cross*np.linalg.solve(self.p,self.cross)).sum(0))>0,'non-PD precision')
        return self

def fit_many(d,tr,te,labels,idx):
    """All candidate fits receive only the labels that can enter the normal equations."""
    check(len(tr)==len(labels) and np.isfinite(labels).all(),'training response')
    guard(d.q,tr,te)
    N,R=features(d.q,d.order,tr,te)
    X=np.column_stack((d.x,N));P=block_diag(d.p,R)
    b=d.p.shape[0]
    # One local column at a time; do not refit a multicomponent mixture.
    A=np.empty((len(tr),X.shape[1]+1));A[:,:-1]=X[tr]
    B=np.empty((len(te),X.shape[1]+1));B[:,:-1]=X[te]
    H=block_diag(P,0.)
    pred=np.empty((len(te),len(idx)),order='F')
    coef=np.zeros((b+1,len(idx)));rel=0.;nit=0
    for jj,j in enumerate(idx):
        if j==-1:
            v,diag=huber(A[:,:-1],labels,P);pred[:,jj]=B[:,:-1]@v
        else:
            H[:b,-1]=H[-1,:b]=d.cross[:,j];H[-1,-1]=d.diag[j]
            A[:,-1]=d.z[tr,j];B[:,-1]=d.z[te,j]
            v,diag=huber(A,labels,H);pred[:,jj]=B@v;coef[-1,jj]=v[-1]
        coef[:b,jj]=v[:b]
        rel=max(rel,diag['relative_grad_inf']);nit=max(nit,diag['iterations'])
    check(np.isfinite(pred).all() and rel<1.e-8,'fit failure')
    return pred,coef,rel,nit

def options(inner,d):
    """Scores ordered B, all grid points in fixed index order, K. No test response here."""
    mean=inner.mean(axis=0);a=len(d.alt)
    check(mean.shape==(a+2,) and np.isfinite(mean).all(),'inner size')
    grid=mean[1:-1];rank=np.argsort(grid,kind='stable');i=int(rank[0])
    s=int(np.argmin(np.where(d.same,grid,np.inf)))
    return dict(B=[-1],K=[a],F=[i],M=rank[:10].tolist(),Z=[s],
        add_K=[int(np.argmin(mean[1:]))],gate=[int(np.argmin(mean[:-1]))-1])
def fit_nested(d,tr,te,inner,y_train):
    """Index mapping makes it impossible to look up any outer-test response."""
    check(y_train.shape==(len(tr),),'packed outer response')
    lookup=np.full(len(d.q),-1,dtype=int);lookup[tr]=np.arange(len(tr))
    check((lookup[te]==-1).all(),'outer response leakage')
    losses=[];maxrel=0.;maxnit=0;sets=[]
    for j,train,val in inner:
        check(min(lookup[train].min(),lookup[val].min())>=0,'outside inner labels')
        pred,_,rel,nit=fit_many(d,train,val,y_train[lookup[train]],range(-1,len(d.alt)+1))
        losses.append(np.median(np.abs(pred-y_train[lookup[val],None]),axis=0))
        sets.append(dict(inner=j,nfit=len(train),nvalidate=len(val),shared=0,
                     fit_hash=digest(train),val_hash=digest(val)))
        maxrel=max(maxrel,rel);maxnit=max(maxnit,nit)
    losses=np.stack(losses)
    pick=options(losses,d)
    keep=sorted({v for u in pick.values() for v in u})
    p,c,rel,nit=fit_many(d,tr,te,y_train,keep)
    pred={name:np.mean(p[:,[keep.index(k) for k in inds]],axis=1) for name,inds in pick.items()}
    maxrel=max(maxrel,rel);maxnit=max(maxnit,nit)
    return dict(pred=pred,pick=pick,losses=losses,keep=keep,pp=p,coef=c,rel=maxrel,nit=maxnit,sets=sets)
def aggregate(rows,group):
    out=[]
    for spec in dict.fromkeys(tuple(r[k] for k in group) for r in rows):
        sub=[r for r in rows if tuple(r[k] for k in group)==spec]
        by={m:[r for r in sub if r['model']==m] for m in dict.fromkeys(x['model'] for x in sub)}
        check(all([i['fold'] for i in g]==[i['fold'] for i in by['B']] for g in by.values()),'score folds')
        m0=np.array([v['mdae'] for v in by['B']]);mf=np.array([v['mdae'] for v in by['F']])
        for m,g in by.items():
            mm=np.array([v['mdae'] for v in g])
            out.append(dict(**dict(zip(group,spec)),model=m,n=sum(v['n'] for v in g),folds=len(g),
                            **{k:float(np.mean([v[k] for v in g])) for k in ('mdae','mae','p90','rmse','bias')},
                            gain_B_pct=100*(1-mm.mean()/m0.mean()),wins_B=int(np.sum(mm<m0)),
                            gain_F_pct=100*(1-mm.mean()/mf.mean()),wins_F=int(np.sum(mm<mf)),
                            over_F_in_B_points=100*(mf.mean()-mm.mean())/m0.mean(),
                            diff_F=float(mf.mean()-mm.mean()),diff_B=float(m0.mean()-mm.mean())))
    return out
