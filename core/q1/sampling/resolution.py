"""Test the physical block definition, not a finer DC data mesh. No water values."""
from rank import (HERE,ROOT,check,make_cases,split,EMPTY,EDGES,I,INTERVAL,read,table,
                  report,sha,np,SmoothComparison,itertools,json)
from operator_cape import blocks
from buried import indicator,screens,gauss_avg
from smooth_transfer import solve_huber
from scipy.linalg import block_diag
from scipy.special import ndtr
from collections import defaultdict
OUT=HERE/'resolution'; WIDTHS=(4,2,1);MODELS=('B','K','Z','ZK')
LOW,HIGH=INTERVAL;MID=(LOW+HIGH)/2
def basis(edges):
    a,i=screens(edges,np.array([I]),(LOW,MID),1.25,.45)
    b,j=screens(edges,np.array([I]),(MID,HIGH),1.25,.45)
    u,g=screens(edges,np.array([I]),INTERVAL,1.25,.45)
    add=max(np.max(abs(a[:,1]+b[:,1]-u[:,1])),np.max(abs(i+j-g)))
    check(add<2.e-12,'caps not additive')
    z=np.column_stack([a,b[:,1]])
    return dict(B=u,K=np.column_stack([u,g]),Z=z,ZK=np.column_stack([z,i,j])),add
def support(w):
    return (*EDGES[:2],np.arange(6.,31.,float(w)))
def kernel(p):
    model,_=blocks(xyzq=(p.xyz,p.q))
    S,ok,_=model.normalized(indicator(model.centers,support(1)))
    check(np.array_equal(ok,p.ok),'different observations')
    def aggregate(w):
        core=S[:,:-1].reshape(len(S),8,6,24//w,w).sum(-1)
        return np.column_stack([core.reshape(len(S),-1),S[:,-1]])
    err=float(np.max(abs(aggregate(4)-p.S)))
    check(err<1.e-9,'block aggregation')
    return {4:p.S,2:aggregate(2),1:S},err
def views(p,w,U):
    def profile(A):
        pos=np.searchsorted(support(w)[2],p.z,side='right')-1
        return A[:-1].reshape(8,6,24//w,-1)[3:5,2:4].mean((0,1))[pos]
    def point(a,b):
        return ndtr((p.z-a)/.45)-ndtr((p.z-b)/.45)
    fx=gauss_avg(EDGES[0],[I[0]],1.25)[3:5].mean()
    fy=gauss_avg(EDGES[1],[I[1]],1.25)[2:4].mean()
    g=fx*fy
    one=np.ones(13);a=point(LOW,MID);b=point(MID,HIGH);z=point(LOW,HIGH)
    by_point=dict(B=np.column_stack([one,z]),K=np.column_stack([one,z,z*g]),
                  Z=np.column_stack([one,a,b]),ZK=np.column_stack([one,a,b,g*a,g*b]))
    by_block={m:profile(A) for m,A in U.items()}
    for arrays in (by_block,by_point):
        check(np.max(abs(arrays['K'][:,1]*g-arrays['K'][:,2]))<1.e-12,'factorization error')
        check(np.max(abs(arrays['ZK'][:,1:3]*g-arrays['ZK'][:,3:5]))<1.e-12,'split error')
    return dict(block=by_block,point=by_point)
def run():
    seal=sha(ROOT/'protocols/11_resolution.md')
    check(seal==(ROOT/'protocols/11.sha256').read_text().split()[0],'record changed')
    p,cases=make_cases()
    S,err=kernel(p)
    base,_=basis(EDGES)
    R={m:A.T@p.H@A/64. for m,A in base.items()}
    check(np.array_equal(base['B'],p.U) and np.max(abs(base['K'][:,-1]-p.G[:,-1]))<1.e-14,'original background')
    print('Verified aggregation',err,flush=True)
    old={(r['date'],r['model']):r for r in read(HERE/'depth/dates.csv')}
    coef=[];days=[];material=[];folds=[];diff=add=grad=0.
    arrays={'kernel1':S[1]}
    for m in MODELS:arrays['penalty_'+m]=R[m]
    for w in WIDTHS:
        U,diff_add=basis(support(w));add=max(add,diff_add)
        maps=views(p,w,U);dateprofiles=defaultdict(list)
        for name,A in U.items():
            arrays['X_'+str(w)+'_'+name]=S[w]@A
            arrays['U_'+str(w)+'_'+name]=A
        for readout,block in maps.items():
            for j,d in enumerate(p.z):
                material.append(dict(width=w,readout=readout,depth_m=d,
                    unsplit=block['B'][j,1],top=block['Z'][j,1],bottom=block['Z'][j,2],
                    localized=block['K'][j,2]))
        for name,date,mask,y in cases:
            nuisance=SmoothComparison(p.S,p.H,base['K'],p.q,eligible=mask,order=p.order,n_electrodes=96)
            for h,(tr,te) in enumerate(list(split(p,mask))+[(np.flatnonzero(mask),EMPTY)],1):
                N,M,P=nuisance._nuisance(tr,te)
                for model,A in U.items():
                    n=A.shape[1];xp=S[w][tr]@A
                    beta,diag=solve_huber(np.column_stack([xp,N]),y[tr],block_diag(R[model],P),nuisance.p)
                    grad=max(grad,diag['relative_gradient'])
                    u=A@beta[:n]
                    info=dict(width=w,survey=name,date=date,model=model)
                    if h<7:
                        v=S[w][te]@u+M@beta[n:]
                        e=abs(y[te]-v)
                        folds.append(dict(**info,fold=h,train=len(tr),test=len(te),mdae=np.median(e),mae=e.mean(),p90=np.quantile(e,.9)))
                    else:
                        coef.append(dict(**info,eligible=len(tr),coefficients=json.dumps(beta[:n].tolist()),grad=diag['relative_gradient']))
                        for mode,block in maps.items():
                            score=block[model]@beta[:n]
                            if mode=='block':
                                pos=np.searchsorted(support(w)[2],p.z,side='right')-1
                                readback=u[:-1].reshape(8,6,24//w)[3:5,2:4].mean((0,1))[pos]
                                check(np.max(abs(readback-score))<1.e-10,'port lift')
                                score=readback
                            dateprofiles[date,model,mode].append(score)
        for (date,m,mode),pieces in dateprofiles.items():
            f=[r for r in folds if r['width']==w and r['date']==date and r['model']==m]
            check(len(f)==6*len(pieces),'fold/date coverage')
            v=np.mean(pieces,axis=0)
            stats={k:np.mean([a[k] for a in f]) for k in ('mdae','mae','p90')}
            if w==4 and mode=='block':
                r=old[date,m]
                diff=max(diff,max(abs(float(r[k])-val) for k,val in stats.items()),
                         float(np.max(abs(v-[float(r[col]) for col in p.names]))))
            days.append(dict(width=w,readout=mode,date=date,model=m,**stats,**dict(zip(p.names,v))))
        print(w,len(folds),len(days),'grad',grad,flush=True)
    check(len(folds)==2160 and len(coef)==360 and len(days)==360,'totals')
    check(diff<1.e-9 and grad<1.e-8,'primary repeat/gradient')
    OUT.mkdir(exist_ok=True)
    np.savez_compressed(OUT/'operators.npz',**arrays)
    files=['operators.npz']
    for name,values in [('coefficients',coef),('dates',days),('features',material),('folds',folds)]:
        table(OUT/(name+'.csv'),values);files.append(name+'.csv')
    info=dict(protocol=seal,script=sha(HERE/'resolution.py'),max_aggregation_error=err,
              max_4m_profile_or_loss_error=diff,max_additivity_error=add,max_gradient=grad,
              n_outer=len(folds),n_full=len(coef),files={k:sha(OUT/k) for k in files})
    report(OUT/'lock.json',info)
    print(info)
if __name__=='__main__':run()
