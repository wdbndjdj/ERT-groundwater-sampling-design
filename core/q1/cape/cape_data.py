"""Unseen-borehole experiment. Archive geometry and eligibility are separate from fitting."""
from operator_cape import *
import datetime as dt
from common import Design,guard,purge,digest
from types import SimpleNamespace
PAIRS=list(itertools.combinations(range(4),2))
FLAGGED=('t0721_1','t0723_1')
def normalize(v):
    return 2.*(v-1.)/(7200.-1.)-1.
def load():
    xyz,q,rr,ikey=geometry()
    with np.load(HERE/'operators/primary.npz') as source:
        check(np.array_equal(q,source['q']) and np.array_equal(xyz,source['xyz']),'operator mismatch')
        screen=source['ok'];geo=source['g']
    s=read(DATA/'surveys.csv');names=[v['survey_id'] for v in s]
    flags=tuple(v['survey_id'] for v in s[2:] if int(v['n_sign_mismatch'])>72 or v['equal_blocks'])
    check(flags==FLAGGED and len(names)==34,'unexpected archive version or flag')
    original=read(DATA/'resistance.csv')
    check([int(r['row_id']) for r in original]==list(range(1,7201)),'resistance ordering')
    R0=np.array([[float(r[n]) for r in original] for n in names])
    mult=np.bincount(ikey,minlength=len(q))
    direction=np.array([int(r['direction']) for r in rr]);p=np.array([int(r['polarity']) for r in rr])
    check(set(direction)=={-1,1} and set(p)=={-1,1},'orientation')
    R=R0*p[None,:]
    valid=np.isfinite(R)&(R*geo[ikey][None,:]>0)
    for ii,r in enumerate(s):
        check(np.sum(~valid[ii])==int(r['n_sign_mismatch']) or np.sum(~valid[ii])==int(r['n_sign_mismatch'])+int(r['n_zero']),'mismatch count')
    def grouped(a):return np.array([np.bincount(ikey,weights=v,minlength=len(q)) for v in a])
    passed=grouped(valid)==mult[None,:]
    with np.errstate(divide='ignore',invalid='ignore'):
        L=grouped(np.where(valid,100.*np.log(abs(R)),0.))/mult[None,:]
    L[~passed]=np.nan
    ok=passed&screen[None,:]
    clean=np.array([i for i in range(1,len(s)) if names[i] not in FLAGGED])
    common=ok[clean].all(0)
    times=[]
    for sign in (1,-1):
        use=direction==sign
        n=np.bincount(ikey[use],minlength=len(q))
        check(np.all(2*n==mult),'unbalanced reciprocal counts')
        times.append(np.bincount(ikey[use],weights=np.arange(1,7201)[use],minlength=len(q))/n)
    x,z=normalize(np.sort(np.stack(times),axis=0))
    order=np.column_stack([x,z,x*x,z*z,x*z])
    wells=(np.arange(96)//24);wq=wells[q];cross=wq.max(1)!=wq.min(1)
    lookup={(a,b):i for i,(a,b) in enumerate(PAIRS,start=1)}
    ind=np.array([lookup.get((int(row.min()),int(row.max())),0) for row in wq])
    check(np.array_equal(cross,ind>0) and np.max((wq!=wq.min(1)[:,None])&(wq!=wq.max(1)[:,None]))==False,'geometry class')
    bands=4*wells+(xyz[:,2].astype(int)-7)//6
    code=np.array([sum(1<<int(k) for k in set(v)) for v in bands[q]],int)
    times0=dt.date(2002,7,16)
    targets=[]
    for j in range(1,len(s)):
        if j==1:a,b,day=0,1,-1
        else:
            a,b=1,j
            day=(dt.date.fromisoformat(s[j]['file_date_from'])-times0).days
        support=ok[a]&ok[b];fixed=support&common
        outcome=L[b]-L[a]
        check(np.isfinite(outcome[support]).all(),'nonfinite accepted outcome')
        phase='pre' if day<0 else ('near' if day<=2 else 'passage' if day<=5 else 'late')
        meta=dict(survey=names[j] if j>1 else 'pre',day=day,phase=phase,flag=int(names[j] in FLAGGED))
        targets.append(SimpleNamespace(meta=meta,support=support,fixed=fixed,y=outcome))
    return SimpleNamespace(q=q,xyz=xyz,wq=wq,fold=ind,bands=code,order=order,common=common,
              screen=screen,cross=cross,targets=targets,mult=mult,ok=ok,record_valid=valid,names=names)
def split(p,k,support):
    a,b=PAIRS[k-1];sel=p.fold==k
    training=~np.isin(p.wq,[a,b]).any(1)
    check(np.sum(sel)==398 and training.sum()==776,'pair count')
    tr=np.flatnonzero(training&support);te=np.flatnonzero(sel&support)
    guard(p.q,tr,te)
    inside=[];seen=np.zeros(len(p.q),int)
    for t in np.unique(p.bands[training]):
        validation=training&(p.bands==t)
        purged=purge(p.q,training,validation)
        inn=np.flatnonzero(purged&support);val=np.flatnonzero(validation&support)
        if not len(val):continue
        guard(p.q,inn,val);seen[val]+=1
        inside.append((int(t),inn,val))
    check(np.array_equal(seen,(training&support).astype(int)),'training labels coverage')
    return tr,te,inside
def design(p,variant='primary',sd=1.25):
    U,G,H=phys(sd=sd)
    with np.load(HERE/'operators'/(variant+'.npz')) as ds:
        S=ds['S'];geom=ds['ok']
        check(np.array_equal(p.q,ds['q']),'row order')
    d=Design(p.q,p.order,S@U,S@G,U.T@H@U/64.,U.T@H@G/64.,(G*(H@G)).sum(0)/64.,ALT,np.array(I),np.ones(len(ALT),bool)).validate()
    check(np.max(abs(d.z[:,-1]-d.z[:,13]))<1.e-13,'known location not on grid')
    return d,S,H,U,G,geom
def audit():
    p=load();d,S,H,U,G,geom=design(p)
    out=HERE/'eligibility'
    sizes=[];support=[];keys=[]
    for j,q in enumerate(p.q):
        keys.append(dict(key_id=j+1,fold=p.fold[j],multiplicity=p.mult[j],band_code=p.bands[j],
            machine=int(p.screen[j]),common=int(p.common[j])))
    for t in p.targets:
        for mode,v in [('fixed',t.fixed),('endpoint',t.support)]:
            meta=dict(**t.meta,population=mode)
            sizes.append(dict(**meta,n_all=len(v),n_geom=int(p.screen.sum()),n_eligible=int(v.sum()),cross=int(np.sum(v&p.cross)),single=int(np.sum(v&~p.cross))))
            for k in range(1,7):
                tr,te,inner=split(p,k,v)
                fits=[len(r[1]) for r in inner];vals=[len(r[2]) for r in inner]
                support.append(dict(**meta,fold=k,test_wells='-'.join(str(a+1) for a in PAIRS[k-1]),ntr=len(tr),nte=len(te),inner_groups=len(inner),
                    minfit=min(fits),maxfit=max(fits),minval=min(vals),maxval=max(vals),shared=0,tr_hash=digest(tr),te_hash=digest(te)))
    table(out/'keys.csv',keys);table(out/'supports.csv',sizes);table(out/'splits.csv',support)
    info={k:[min(r[k] for r in support),max(r[k] for r in support)] for k in ('ntr','nte','inner_groups','minfit','minval')}
    info.update(n_keys=len(p.q),cross_all=int(p.cross.sum()),n_common=int(p.common.sum()),n_common_cross=int((p.common&p.cross).sum()),n_common_single=int((p.common&~p.cross).sum()),n_records=int(p.record_valid.size),n_dates=len(set(t.meta['day'] for t in p.targets if t.meta['day']>=0)),flags=FLAGGED)
    report(out/'checks.json',info);print(info)
if __name__=='__main__':audit()
