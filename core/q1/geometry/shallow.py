"""Norm- and sign-constrained shallow mimicry.

Compare one fixed surveyed-screen shape with 64 top-layer block responses.
By default no field responses, source strengths or outcome masks are used.
Optional --field evaluates the six previously fixed one-column surrogates.
"""
import os,sys
for _k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_k]='1'
sys.dont_write_bytecode=True
import json,csv,hashlib,argparse
import numpy as np
from scipy.optimize import nnls
from geometry_only import HERE,design,support,write,metric
from contrast import Quotient
from ertstudy import H
from specificity import XYZ

OUT=HERE/'shallow'
TOP=np.arange(0,256,4)
R=np.linalg.cholesky(H[np.ix_(TOP,TOP)]).T


def solve(B,d,orientation,budget):
    """Minimize ||B w-d|| with ||R w|| <= budget and optional sign restriction.

    With orientation ±1 use x=orientation*w >= 0. We solve the penalized
    subproblem for a bracketed dual multiplier, verifying the KKT conditions.
    Precision units follow the original block regularizer without a free sheet.
    """
    if orientation not in (0,1,-1):raise ValueError(orientation)
    sign=orientation or 1
    A=sign*B
    G=R.T@R
    if not orientation:
        X,Y,Z=np.linalg.svd(np.linalg.solve(R.T,A.T).T,full_matrices=False)
        keep=Y>np.finfo(float).eps*max(A.shape)*Y[0]
        X=X[:,keep];Y=Y[keep];Z=Z[keep]
        factors=Y*(X.T@d)
        decoder=np.linalg.solve(R,Z.T)
        def solve_at(lam):return decoder@(factors/(Y**2+lam))
    else:
        rhs=np.r_[d,np.zeros(B.shape[1])]
        def solve_at(lam):
            return nnls(np.vstack((A,np.sqrt(lam)*R)),rhs,maxiter=5000)[0]
    lam=0.;x=solve_at(lam)
    if budget is not None and np.linalg.norm(R@x)>budget:
        a=0.;b=1.
        while np.linalg.norm(R@solve_at(b))>budget:b*=2.
        for _ in range(80):
            mid=(a+b)/2.
            if np.linalg.norm(R@solve_at(mid))>budget:a=mid
            else:b=mid
        lam=b;x=solve_at(lam)
        assert abs(np.linalg.norm(R@x)-budget)<1.e-8
    residual=A@x-d
    grad=A.T@residual+lam*G@x
    if orientation:
        assert min(x)>=0.
        grad=np.where(x>1.e-10,grad,np.minimum(grad,0.))
    kkt=np.linalg.norm(grad,np.inf)/(1.+np.linalg.norm(A.T@d,np.inf))
    assert kkt<1.e-8,(orientation,budget,kkt)
    return sign*x,lam,kkt


def geometry():
    OUT.mkdir(exist_ok=True)
    obj=design()
    index=obj['ok']
    u=obj['source']
    scale=np.sqrt(u@H@u)
    assert len(TOP)==64 and np.all(XYZ[TOP,2]<.7)
    results=[];coefficients=[];errors=[]
    for fold in range(6):
        # 0 = all 1,980 rows with one shared patch and nuisance vector.
        i=np.flatnonzero(index if fold==0 else (index&(obj['strict_fold']==fold)))
        s=support(obj,i)
        for case in ('constant','order','electrode'):
            N=np.delete(s['base'],1,axis=1)
            if case=='constant':N=N[:,:1]
            if case=='electrode':N=np.column_stack((N,s['E']))
            M=Quotient(N)
            B=M.profile(s['shall']);d=M.profile(s['d'])
            norm=np.linalg.norm(d)
            names=dict(fold=fold,n=len(i),case=case,nuisance_rank=M.rank,
                       projected_rms=norm/np.sqrt(len(i)),rank_B=np.linalg.matrix_rank(B))
            sheet=B.sum(axis=1)
            res_sheet=np.linalg.norm(d-sheet*((d@sheet)/(sheet@sheet)))
            names.update(sheet_rms=res_sheet/np.sqrt(len(i)),sheet_ratio=res_sheet/norm)
            for orientation in (0,1,-1):
                cond={0:'signed',1:'same',-1:'opposite'}[orientation]
                for mult in (1.,2.,None):
                    budget=None if mult is None else mult*scale
                    w,lam,kkt=solve(B,d,orientation,budget)
                    residual=d-B@w;nr=np.linalg.norm(residual)
                    base=s['d']-s['shall']@w
                    h=np.linalg.lstsq(N,base,rcond=None)[0]
                    errors.append(float(np.max(abs(base-N@h-residual))))
                    if orientation==0 and mult is None and case=='electrode':
                        official=metric(s,'patchy').profile(s['d'])
                        errors.append(float(np.max(abs(residual-official))))
                    entry=dict(**names,orientation=cond,budget='free' if mult is None else mult,
                        lambda_dual=lam,kkt=kkt,norm_ratio=np.linalg.norm(R@w)/scale,
                        min_top=w.min(),max_top=w.max(),nonzero=int((abs(w)>1.e-8).sum()),
                        residual_rms=nr/np.sqrt(len(i)),relative_to_no_sheet=nr/norm,
                        relative_to_sheet=nr/res_sheet,energy_ratio_to_sheet=(nr/res_sheet)**2)
                    results.append(entry)
                    coefficients.append(dict(fold=fold,case=case,orientation=cond,budget=entry['budget'],
                                        **{f'cell{j:03d}':v for j,v in zip(TOP,w)}))
                    if (fold==0 and mult!=2.) or (case=='electrode' and orientation==0):
                        print(fold,case,cond,mult,*[round(entry[w],5) for w in
                                ('relative_to_no_sheet','relative_to_sheet','norm_ratio','min_top','max_top')])
    assert max(errors)<1.e-7
    write(OUT/'cases.csv',results);write(OUT/'patches.csv',coefficients)
    write(OUT/'top.csv',[dict(cell=j,x=XYZ[j,0],y=XYZ[j,1],z=XYZ[j,2]) for j in TOP])
    audit=dict(screen_H_norm=scale,max_reconstruction_error=max(errors),
               max_kkt=max(row['kkt'] for row in results),design_rows=int(index.sum()),
               n_scenarios=len(results),uses_field_responses=False)
    (OUT/'checks.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf8')
    print(audit)


def fixed_shapes():
    from wet_controls import modes
    U=modes();base=U[:,:2];ref=U[:,2]
    with (OUT/'patches.csv').open(encoding='utf8') as f:rows=list(csv.DictReader(f))
    choices={'B':base,'K':U[:,:3]}
    for case in ('electrode','constant'):
        for name in ('signed','same','opposite'):
            row,=[r for r in rows if r['fold']=='0' and r['budget']=='1.0'
                     and r['case']==case and r['orientation']==name]
            w=np.zeros(len(ref));w[TOP]=[float(row[f'cell{j:03d}']) for j in TOP]
            assert abs(w@H@w-ref@H@ref)<1.e-8
            if name=='same':assert min(w)>=0.
            if name=='opposite':assert max(w)<=0.
            choices[case+'_'+name]=np.column_stack((base,w))
    return choices


def fit(S,models,N,P,tr,te,y_train):
    from scipy.linalg import block_diag
    from wet_controls import huber,RIDGE,DELTA
    assert len(y_train)==len(tr) and not np.any(N[te,5:])
    assert DELTA==1.5 and RIDGE==1./64
    result={};info={}
    for name,U in models.items():
        X=np.column_stack((S@U,N))
        penalty=block_diag(RIDGE*U.T@H@U,P)
        beta,diag=huber(X[tr],y_train,penalty)
        result[name]=X[te]@beta
        info[name]=dict(iterations=diag['iterations'],relative_gradient=diag['relative_grad_inf'],
                        local_coef=beta[2] if name!='B' else '')
    return result,info


def field():
    from ertstudy import load_pairs,scores,CFG
    from nuisance_check import covariates
    from decompose import load
    import challenge_bounds as c
    out=OUT/'field';out.mkdir(exist_ok=True)
    path=HERE/'SHALLOW_PROTOCOL.md'
    choices=fixed_shapes()
    p=load_pairs()
    data=load('design');S=data['S']
    assert np.array_equal(p.keys,data['keys']) and np.array_equal(data['abmn'],p.abmn+1)
    jobs=[('endpoints',e) for e in (3,9)]+[('intersection',e) for e in CFG['bracketed']]
    by_ep={e:data['ok']&p.ok[e-1]&p.ok[e+1] for e in CFG['bracketed']}
    common=np.logical_and.reduce(list(by_ep.values()))
    assert int(common.sum())==1810
    rows=[];preds=[];means=[];errors=[]
    for pop,e in jobs:
        ep=f't{e:02d}'
        valid=by_ep[e] if pop=='endpoints' else common
        spec=dict(population=pop,epoch=ep)
        panels={name:[] for name in choices}
        for k in range(1,6):
            outer=p.folds['strict_fold']==k
            excluded=np.unique(p.abmn[outer])
            tr=np.flatnonzero(valid&~np.isin(p.abmn,excluded).any(axis=1))
            te=np.flatnonzero(valid&outer)
            assert not np.intersect1d(p.abmn[tr],p.abmn[te]).size
            N,P=covariates(p,e,tr,'inc_1.2')
            ytr=p.mean[e+1,tr]-p.mean[e-1,tr]
            result,diagnostic=fit(S,choices,N,P,tr,te,ytr)
            with np.load(c.ROOT/f'{pop}_{ep}_f{k}.npz',allow_pickle=False) as ref:
                assert np.array_equal(tr,ref['tr']) and np.array_equal(te,ref['te'])
                errors+= [float(np.max(abs(result[m]-ref[m]))) for m in ('B','K')]
            y=p.mean[e+1,te]-p.mean[e-1,te]
            for name,g in result.items():
                stats=scores(y,g)
                rows.append(dict(**spec,fold=k,model=name,n_train=len(tr),**stats,**diagnostic[name]))
                panels[name].append([stats['mdae'],stats['mae']])
            preds.extend(dict(**spec,fold=k,row0=v,key=p.keys[v],observed=y[i],
                              **{m:g[i] for m,g in result.items()}) for i,v in enumerate(te))
        for m,score in panels.items():
            record=dict(**spec,model=m,n=int(valid.sum()))
            for j,stat in enumerate(('mdae','mae')):
                z=np.array(score)[:,j]
                record[stat]=np.mean(z)
                for comparison in ('K','B'):
                    comp=np.array(panels[comparison])[:,j]
                    record[stat+'_minus_'+comparison]=(z-comp).mean()
                    record[stat+'_wins_vs_'+comparison]=sum(z<comp)
            means.append(record)
        print(pop,ep,*(f"{r['model']}={r['mdae']:.5f}" for r in means[-len(choices):]))
    assert max(errors)<1.e-8 and len(rows)==45*8
    for name,items in [('folds',rows),('means',means),('predictions',preds)]:
        write(out/f'{name}.csv',items)
    digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    audit=dict(protocol_sha256=digest(path),shapes_sha256=digest(OUT/'patches.csv'),
          references_max_abs_error=max(errors),max_gradient=max(r['relative_gradient'] for r in rows),
          n_fits=len(rows),n_surrogate_fits=45*6,n_predictions=len(preds),shared_electrodes=0,
          construction='pooled acquisition template only; fixed before field scoring')
    (out/'checks.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf8')
    print(audit)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--field',action='store_true')
    if ap.parse_args().field:field()
    else:geometry()
