"""Fast all-candidate 5% sensitivity. The only imported project solver is the
shared fit_many primitive. Workers do not load any response file and receive
the eligible outer-training labels only. No raw resistance table is copied."""
from pathlib import Path
import os,sys,hashlib,time,csv,json,argparse
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent; OUT=HERE/'r5'
sys.path.insert(0,str(HERE.parent/'challenge'))
from common import fit_many
from types import SimpleNamespace
from concurrent.futures import ProcessPoolExecutor
from irls import GRID,KNOWN,basis
import numpy as np

def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def rows(file):
    with Path(file).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def data():
    src=HERE.parent/'external_na'/'derived'
    geom=rows(src/'geometry.csv');obs=rows(src/'resistance.csv')
    # Driver only. Never use these arrays in a worker.
    names=[k for k in obs[0] if k!='row_id']
    assert names[:2]==['bg0627_0628','bg0711_0715']
    assert len(geom)==len(obs)==7200 and len(names)==34
    assert all(int(a['row_id'])==int(b['row_id'])==i for i,(a,b) in enumerate(zip(geom,obs),1))
    inv=np.array([int(z['key_id'])-1 for z in geom]);n=np.bincount(inv)
    R=np.array([[float(z[k]) for k in names] for z in obs])
    values=np.zeros((len(n),len(names)))
    with np.errstate(divide='ignore'):
        np.add.at(values,inv,100*np.log(abs(R)))
    values/=n[:,None]
    return {'pre':values[:,1]-values[:,0],**{s:values[:,i]-values[:,1] for i,s in enumerate(names) if i>=2}}

def init():
    global layout,d
    meta=json.loads((OUT/'layout.json').read_text(encoding='utf-8'))
    assert meta['layout_sha256']==digest(OUT/'layout.npz')
    with np.load(OUT/'layout.npz') as f:layout={k:f[k] for k in f.files}
    with np.load(HERE.parent/'cape'/'operators'/'primary.npz') as op:
        assert np.array_equal(op['q'],layout['q'])
        X,Q=basis(op['S'])
    d=SimpleNamespace(q=layout['q'],order=layout['order'],x=X[:,:2],z=X[:,2:119],
                      p=Q[:2,:2],cross=Q[:2,2:119],diag=np.diag(Q)[2:119])

def one(job):
    name,k,packed=job
    tr=layout[name+'_tr'+str(k)]; te=layout[name+'_te'+str(k)]; ok=layout[name]
    assert len(tr)==len(packed) and np.isfinite(packed).all()
    inv=np.full(len(ok),-1,int);inv[tr]=np.arange(len(tr));assert np.all(inv[te]==-1)
    vals=np.full((len(tr),117),np.nan); maxrel=0.; maxnit=0; groups=0
    for a,b in zip(layout[f'fit_{k}'],layout[f'val_{k}']):
        t=np.flatnonzero(a&ok);v=np.flatnonzero(b&ok)
        if not len(v):continue
        assert len(t)>0 and min(inv[t].min(),inv[v].min())>=0
        assert np.isnan(vals[inv[v]]).all()
        pred,_,rel,it=fit_many(d,t,v,packed[inv[t]],range(117))
        vals[inv[v]]=abs(pred-packed[inv[v],None])
        maxrel=max(maxrel,rel);maxnit=max(maxnit,it);groups+=1
    assert np.isfinite(vals).all()
    scores=np.median(vals,axis=0)
    # Orbit definitions depend on geometry only. No held-out observation is read.
    other=np.array([GRID.index((14-x,y) if k==1 else (x,10-y) if k==6 else (x,y)) for x,y in GRID])
    mirror_error=float(np.max(abs(scores-scores[other])))
    assert mirror_error<1e-8
    pooled=.5*(scores+scores[other])
    rank=np.argsort(pooled,kind='stable')
    i=rank[0]
    fw=np.zeros(117);fw[i]=1.;fw=(fw+fw[other])/2
    mw=np.zeros(117);mw[rank[:10]]=.1;mw=(mw+mw[other])/2
    assert np.isclose(fw.sum(),1.) and np.isclose(mw.sum(),1.)
    preds,betas,rel,it=fit_many(d,tr,te,packed,range(-1,117))
    maxrel=max(maxrel,rel);maxnit=max(maxnit,it)
    I=preds[:,1+KNOWN]; P=preds[:,1+GRID.index((12,5))]
    if k==1:assert np.max(abs(betas[:,1+KNOWN]-betas[:,1+GRID.index((12,5))]))<1.e-7
    pred=np.column_stack((preds[:,0],I,preds[:,1:]@fw,preds[:,1:]@mw,P))
    assert np.isfinite(pred).all() and np.isfinite(scores).all() and maxrel<1.e-8
    dst=OUT/'fits'/f'{name}_f{k}.npz'
    tmp=dst.with_suffix('.temp.npz')
    np.savez_compressed(tmp,tr=tr,te=te,pred=pred,scores=scores,rank=rank,fw=fw,mw=mw,
                        groups=groups,maxrel=maxrel,maxnit=maxnit,mirror_error=mirror_error)
    tmp.replace(dst)
    return name,k,groups,maxrel,maxnit,mirror_error

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=2,choices=[1,2,3])
    parser.add_argument('--resume',action='store_true')
    args=parser.parse_args()
    labels=data();start=time.perf_counter()
    tasks=[]
    with np.load(OUT/'layout.npz') as design:
        for row in rows(OUT/'splits.csv'):
            s=row['survey'];k=int(row['fold']);tr=design[s+'_tr'+str(k)]
            if args.resume and (OUT/'fits'/f'{s}_f{k}.npz').exists():continue
            tasks.append((s,k,labels[s][tr].copy()))
    print(f'{len(tasks)} splits, {args.workers} workers',flush=True)
    with ProcessPoolExecutor(max_workers=args.workers,initializer=init) as pool:
        for i,(s,k,g,r,n,delta) in enumerate(pool.map(one,tasks),1):
            if k==6 or i<=3 or i==len(tasks):
                print(f'{i:3} {s:8} f{k} {g} groups, rel {r:.2g}, nit {n}, mirrored delta {delta:.2g}, {time.perf_counter()-start:.1f}s',flush=True)
if __name__=='__main__':main()
