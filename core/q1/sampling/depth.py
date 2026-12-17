"""Electrical-only stage of the depth vs horizontal degree-of-freedom check."""
from rank import (ROOT,HERE,check,OUT,make_cases,split,to_mls,EMPTY,EDGES,I,INTERVAL,
                   read,table,report,sha,np,SmoothComparison,dt,itertools,ZERO,json)
from smooth_transfer import solve_huber
from buried import screens
from scipy.linalg import block_diag
from math import atan2,gcd
from itertools import combinations

DST=HERE/'depth'
def standard(v):
    x,y=map(int,v);d=gcd(abs(x),abs(y))
    check(d>0,'zero direction');return x//d,y//d
def action(values,k):
    s=sorted(values,reverse=True)[k-1]
    take=tuple(i for i,x in enumerate(values) if x>s)
    ties=tuple(i for i,x in enumerate(values) if x==s)
    return tuple(sorted(tuple(sorted(take+extra)) for extra in combinations(ties,k-len(take))))
def keysets(z,k):
    return action(list(np.round(z,8)),k)
def enumerate_rules(features,k):
    # All dot products used to form ties are exact Python integer arithmetic.
    points=[tuple(map(int,a)) for a in np.rint(features*1.e8)]
    lines=set()
    for (a,b),(c,d) in combinations(points,2):
        if (a,b)==(c,d):continue
        lines.add(standard((d-b,a-c)));lines.add(standard((b-d,c-a)))
    rays=sorted(lines,key=lambda v:atan2(v[1],v[0]))
    assert len(rays)>2
    sectors=[]
    for a,b in zip(rays,rays[1:]+rays[:1]):
        check(a[0]*b[1]-a[1]*b[0]>0,'angular gap')
        sectors.append(standard((a[0]+b[0],a[1]+b[1])))
    def score(v):return action([a*v[0]+b*v[1] for a,b in points],k)
    policies={}
    for kind,vs in [('ray',rays),('sector',sectors),('origin',[(0,0)])]:
        for v in vs:policies.setdefault(score(v),[]).append((kind,v))
    rng=np.random.default_rng(816497+k)
    for v in rng.integers(-10**8,10**8,size=(10000,2)):
        check(score((int(v[0]),int(v[1]))) in policies,'missing action')
    return policies,len(rays)
def catalogue(p,fr):
    outputs=[];bank={};stats={}
    for k in (1,2,4):
        rules,rays=enumerate_rules(fr,k)
        choices={keysets(s*p.vertical,k) for s in (1,0,-1)}
        stats[k]=dict(rays=rays,policies=len(rules),original=len(choices),nested=choices.issubset(rules))
        bank[k]=rules
        for j,(q,witness) in enumerate(rules.items(),start=1):
            outputs.append(dict(k=k,policy=j,n_sets=len(q),also_unsplit=int(q in choices),
                n_rays=sum(m=='ray' for m,_ in witness),n_sectors=sum(m=='sector' for m,_ in witness),
                origin=int(any(m=='origin' for m,_ in witness)),sets=json.dumps(q,separators=(',',':')),
                witness=json.dumps(witness[0],separators=(',',':'))))
    table(DST/'catalogue.csv',outputs)
    return bank,stats
def run():
    p,cases=make_cases()
    half=np.mean(INTERVAL)
    A,a=screens(EDGES,np.array([I]),(INTERVAL[0],half),1.25,.45)
    B,b=screens(EDGES,np.array([I]),(half,INTERVAL[1]),1.25,.45)
    err=max(np.max(abs(A[:,1]+B[:,1]-p.U[:,1])),np.max(abs(a[:,0]+b[:,0]-p.G[:,-1])))
    check(err<1e-12,'non-nested physical basis')
    fixed=np.column_stack([p.U,p.G[:,-1]])
    z=np.column_stack([A,B[:,1]])
    models=dict(B=p.U,K=fixed,Z=z,ZK=np.column_stack([z,a,b]))
    fr=np.column_stack([to_mls(p,A[:,1]),to_mls(p,B[:,1])])
    table(DST/'features.csv',[dict(port=n,depth_m=v,layer=j,unsplit=u,z1=f[0],z2=f[1])
                              for n,v,j,u,f in zip(p.names,p.z,p.layer,p.vertical,fr)])
    bank,stats=catalogue(p,fr)
    print(stats,flush=True)
    fold=[];profs=[];days=[];policies=[];maxgrad=0.;diff=0.
    locked=read(OUT/'profiles.csv')
    for name,date,mask,y in cases:
        solver=SmoothComparison(p.S,p.H,fixed,p.q,eligible=mask,order=p.order,n_electrodes=96)
        partitions=list(split(p,mask))+[(np.flatnonzero(mask),EMPTY)]
        for h,(tr,te) in enumerate(partitions,1):
            N,M,P=solver._nuisance(tr,te)
            for model,U in models.items():
                xp=p.S[tr]@U;H=block_diag(U.T@p.H@U/64.,P)
                coeff,diag=solve_huber(np.column_stack([xp,N]),y[tr],H,solver.p)
                maxgrad=max(maxgrad,diag['relative_gradient'])
                u=U@coeff[:U.shape[1]]
                if h<7:
                    pred=p.S[te]@u+M@coeff[U.shape[1]:]
                    er=abs(pred-y[te])
                    fold.append(dict(survey=name,date=date,fold=h,model=model,ntrain=len(tr),ntest=len(te),
                                     mdae=np.median(er),mae=er.mean(),p90=np.quantile(er,.90)))
                else:
                    v=to_mls(p,u)
                    profs.append(dict(survey=name,date=date,model=model,**dict(zip(p.names,v))))
                    if model in ('B','K'):
                        ref,=[a for a in locked if a['survey']==name and a['model']==model]
                        diff=max(diff,np.max(abs(v-[float(ref[q]) for q in p.names])))
    check(diff<1e-9 and maxgrad<1e-8,'numerical mismatch')
    for date,m in itertools.product(sorted({r['date'] for r in profs}),models):
        day=(dt.date.fromisoformat(date)-ZERO).days
        phase='near' if day<=2 else ('passage' if day<=5 else 'late')
        gr=[r for r in profs if r['model']==m and r['date']==date]
        score=np.mean([[a[n] for n in p.names] for a in gr],axis=0)
        ev=[r for r in fold if r['model']==m and r['date']==date]
        check(len(ev)==6*len(gr),'date')
        where=dict(date=date,day=day,phase=phase,model=m,n_surveys=len(gr))
        days.append(dict(**where,**{f:np.mean([a[f] for a in ev]) for f in ('mdae','mae','p90')},**dict(zip(p.names,score))))
        for k in bank:
            sel=keysets(score,k)
            emp=list(bank[k]).index(sel)+1 if sel in bank[k] else 0
            policies.append(dict(**where,k=k,policy=emp,n_sets=len(sel),sets=json.dumps(sel,separators=(',',':'))))
    phases=[]
    for phase,m in itertools.product(('near','passage','late','all'),models):
        ev=[r for r in days if r['model']==m and (r['phase']==phase or phase=='all')]
        phases.append(dict(phase=phase,model=m,n_dates=len(ev),**{f:np.mean([a[f] for a in ev]) for f in ('mdae','mae','p90')}))
    for file,vals in [('folds',fold),('profiles',profs),('dates',days),('actions',policies),('phases',phases)]:
        table(DST/(file+'.csv'),vals)
    diag=dict(script=sha(HERE/'depth.py'),protocol=sha(ROOT/'protocols/09_depth.md'),n_outer=len(fold),n_all=len(profs),
              matrix_reconstruction=err,max_gradient=maxgrad,max_error_vs07=diff,catalogue=stats,
              missing_actions=sum(r['policy']==0 for r in policies),checked_directions=30000,
              files={f:sha(DST/f) for f in ('features.csv','catalogue.csv','folds.csv','profiles.csv','dates.csv','actions.csv','phases.csv')})
    report(DST/'lock.json',diag)
    print(json.dumps(diag),flush=True)
if __name__=='__main__':
    run()
