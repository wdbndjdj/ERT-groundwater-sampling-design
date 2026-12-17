"""Post-outcome study: keep a choice fixed, shift the dates, and restrict signs."""
from score import *
from depth import action,standard
from itertools import combinations
from math import atan2,pi
def catalogue(k):
    r=rows(HERE/'depth/catalogue.csv')
    a=rows(HERE/'depth/features.csv')
    ids={tuple(tuple(i) for i in json.loads(v['sets'])):int(v['policy']) for v in r if int(v['k'])==k}
    coord=[tuple(int(round(1e8*float(v[x]))) for x in ['z1','z2']) for v in a]
    check(all(x+y==int(round(1e8*float(z['unsplit']))) for (x,y),z in zip(coord,a)),'split roundoff')
    rays=set([(1,0),(0,1),(-1,0),(0,-1)])
    for (x,y),(u,v) in combinations(coord,2):
        if (x,y)!=(u,v):rays.update([standard((y-v,u-x)),standard((v-y,x-u))])
    rays=sorted(rays,key=lambda v:atan2(v[1],v[0]))
    def key(t):
        i,j=t
        return ids[action([x*i+y*j for x,y in coord],k)]
    full={key((0,0))};positive=set(full)
    measures=Counter();width=[];examples={}
    for u,v in zip(rays,rays[1:]+rays[:1]):
        w=standard((u[0]+v[0],u[1]+v[1]))
        rad=atan2(u[0]*v[1]-u[1]*v[0],u[0]*v[0]+u[1]*v[1])
        check(0<rad<pi,'angle')
        for x in (u,w):
            full.add(key(x))
            if min(x)>=0:positive.add(key(x))
        measures[key(w)]+=rad*180/pi
        examples[key(w)]=str(w)
    check(abs(sum(measures.values())-360)<1e-8 and full==set(ids.values()),'angular coverage')
    for q,j in ids.items():
        width.append(dict(k=k,policy=j,angles_deg=measures[j],nonnegative=int(j in positive),
                          n_completions=len(q),representative=examples.get(j,'')))
    return width,ids,positive,{key((0,0)),key((1,1)),key((-1,-1))},{key((0,0)),key((1,1))}
def run():
    x,ports,z,vert=load();samples=water(ports)
    prof=rows(HERE/'depth/dates.csv')
    allms=['B','K','F','Z','ZK','smooth','background','matched','informed','shallow','centre','uniform','persistence']
    reference=rows(OUT/'daily.csv')+rows(OUT/'frontier_daily.csv')
    target={(r['variant'],r.get('decision',r.get('date')),r['model']):float(r['regret']) for r in reference}
    prep=np.nanmedian(np.concatenate([a for t,a in samples.items() if dt.date(2002,7,11)<=t<=dt.date(2002,7,15)]),axis=0)
    obs={t:np.nanmedian(v,axis=0)-prep for t,v in samples.items() if np.isfinite(v).any(0).all()}
    cases=[];lags=[];floors=[];widths=[];stable=[]
    for k in [1,2,4]:
        widths.extend(catalogue(k)[0])
    for variant,k in [('primary',2),('budget1',1),('budget4',4),('signed',2)]:
        _,ids,positive,one,same_pos=catalogue(k)
        dates=list(sorted(x));days=[t.isoformat() for t in dates];n=len(days)
        Y=np.array([obs[t+dt.timedelta(days=1)] for t in dates])
        if variant!='signed':Y=np.maximum(0.,Y)
        A={}
        for m in allms:A[m]=[]
        for i,t in enumerate(dates):
            u={r['model']:np.array([float(r[p]) for p in ports]) for r in prof if r['date']==days[i]}
            A0={**x[t],**u,'persistence':obs[t],'shallow':-z,'centre':-abs(z-14.60),'uniform':np.zeros_like(z)}
            for m,v in A0.items():A[m].append(v)
        def risk(q):
            return Y.max(1)-Y[:,np.asarray(q)].max(axis=2).mean(axis=1)
        catalogue_risk={j:risk(q) for q,j in ids.items()}
        for label,fam in [('one',one),('one_positive',same_pos),('two',set(ids.values())),('two_positive',positive)]:
            matrix=np.array([catalogue_risk[i] for i in sorted(fam)])
            best=matrix.min(0);fixed=matrix.mean(1)
            floors.append(dict(variant=variant,k=k,family=label,count=len(fam),best_individual=best.mean(),
                    best_constant=fixed.min(),best_id=sorted(fam)[int(fixed.argmin())],
                    opportunity=fixed.min()-best.mean(),zero=int(sum(best<1e-9))))
        for m,arr in A.items():
            options=[candidates(v,k) for v in arr]
            R=np.stack([risk(q) for q in options])
            aligned=np.diag(R)
            check(np.max(abs(aligned-[target[variant,t,m] for t in days]))<1.e-7,'score readback '+m)
            shifts=[np.diag(np.roll(R,i,axis=0)).mean() for i in range(n)]
            check(abs(R.mean()-np.mean(shifts))<1e-9,'improper means')
            c=Counter(tuple(w) for w in options)
            keep=sum(ids.get(tuple(w)) in positive for w in options)
            cases.append(dict(variant=variant,k=k,model=m,n=n,n_choices=len(c),repeat_most=max(c.values()),
                 inside_positive=keep,actual=float(aligned.mean()),repeat_first=float(R[0].mean()),shuffled=float(R.mean()),
                 alignment_gain=float(R.mean()-aligned.mean()),min_cyclic=min(shifts),max_cyclic=max(shifts),
                 n_changed_outcomes=int(sum(abs(R[0]-aligned)>1e-8)),
                 repeated_first_no_day0=R[0,1:].mean(),actual_no_day0=aligned[1:].mean()))
            for i,a in enumerate(shifts):lags.append(dict(variant=variant,k=k,model=m,offset=i,regret=a))
            if m in ('K','B','F','Z','ZK','background','informed','matched','smooth'):
                for prec in (2,4,6,8,10,12,14,None):
                    rr=[candidates(v,k,prec) for v in arr]
                    reg=[risk(q)[i] for i,q in enumerate(rr)]
                    stable.append(dict(variant=variant,k=k,model=m,precision=prec if prec is not None else 'raw',
                            regret=np.mean(reg),n_changed=sum(a!=b for a,b in zip(rr,options))))
    for file,data in [('signs',floors),('angles',widths),('alignment',cases),('shifts',lags),('precision',stable)]:write(file,data)
    print('checked scheduling and policy geometry',len(cases),len(lags),len(floors),len(stable))
if __name__=='__main__':run()
