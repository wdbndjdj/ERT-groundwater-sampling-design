"""Compare fitted actions to *hindsight* capacity. Never refit to water."""
from score import (HERE,ROOT,OUT,json,rows,write,sha,check,load,water,dt,perf,np,Counter)
from itertools import groupby
D=HERE/'depth'
def run():
    seal=json.loads((D/'lock.json').read_text())
    check(seal['protocol']==sha(ROOT/'protocols/09_depth.md'),'altered record')
    check(seal['script']==sha(HERE/'depth.py'),'script')
    for f,h in seal['files'].items():check(sha(D/f)==h,'altered electrical '+f)
    check(seal['missing_actions']==0 and all(o['nested'] for o in seal['catalogue'].values()),'action class')
    X,ports,depth,h=load()
    obs=water(ports)
    pre=np.concatenate([r for d,r in obs.items() if dt.date(2002,7,11)<=d<=dt.date(2002,7,15)])
    actions=rows(D/'actions.csv');catalogue=rows(D/'catalogue.csv')
    reference=rows(OUT/'daily.csv')
    expected={(r['variant'],r['decision'],r['model']):float(r['regret']) for r in reference}
    daily=[];summary=[];all_scores=[];cohort=[];d=0.
    for case in ('primary','signed','means','same_day','omit_day0','min3','budget1','budget4'):
        k={'budget1':1,'budget4':4}.get(case,2)
        rules={int(r['policy']):json.loads(r['sets']) for r in catalogue if int(r['k'])==k}
        original=[int(r['policy']) for r in catalogue if int(r['k'])==k and int(r['also_unsplit'])]
        fun=np.nanmean if case=='means' else np.nanmedian
        for t in X:
            ts=t.isoformat()
            t1=t+dt.timedelta(days=int(case!='same_day'))
            if (case,ts,'B') not in expected:continue
            y=fun(obs[t1],axis=0)-fun(pre,axis=0)
            if case!='signed':y=np.maximum(0.,y)
            common=dict(variant=case,k=k,date=ts,target=t1,oracle=y.max())
            scores={i:perf(q,y) for i,q in rules.items()}
            r0=min(scores[i][1] for i in original)
            r1=min(w[1] for w in scores.values())
            check(r1<=r0+1.e-10,'non-nested')
            for i in scores:
                all_scores.append(dict(**common,policy=i,original=int(i in original),utility=scores[i][0],
                                regret=scores[i][1],equal_best=scores[i][2]))
            for r in actions:
                if int(r['k'])!=k or r['date']!=ts:continue
                i=int(r['policy']);m=r['model'];floor=r0 if m in ('B','K') else r1
                check(json.loads(r['sets'])==rules[i] and (m not in ('B','K') or i in original),'action miss')
                util,reg,hit,lo,hi=scores[i]
                if m in ('B','K'):d=max(d,abs(reg-expected[case,ts,m]))
                check(reg>=floor-1.e-10,'floor')
                daily.append(dict(**common,model=m,policy=i,utility=util,regret=reg,equal_best=hit,
                                  floor=floor,selection=reg-floor,floor_B=r0,floor_Z=r1))
        for m in ('B','K','Z','ZK'):
            s=[r for r in daily if r['variant']==case and r['model']==m]
            ag={h:np.mean([e[h] for e in s]) for h in ('oracle','utility','regret','equal_best','floor','selection','floor_B','floor_Z')}
            check(abs(ag['regret']-ag['floor']-ag['selection'])<1.e-8,'partition')
            summary.append(dict(variant=case,k=k,model=m,n=len(s),**ag))
        for m0,m1 in [('K','Z'),('B','Z'),('K','ZK'),('Z','ZK'),('B','K')]:
            t0={r['date']:r for r in daily if r['variant']==case and r['model']==m0}
            t1={r['date']:r for r in daily if r['variant']==case and r['model']==m1}
            gain=np.array([t0[j]['regret']-t1[j]['regret'] for j in t0])
            drop=np.array([np.mean(np.delete(gain,i)) for i in range(len(gain))])
            drop2=np.array([np.mean(np.delete(gain,[i,i+1])) for i in range(len(gain)-1)])
            cohort.append(dict(variant=case,k=k,base=m0,alternative=m1,gain=gain.mean(),win=(gain>1e-9).sum(),
                 tie=(abs(gain)<=1e-9).sum(),loss=(gain< -1e-9).sum(),same_action=sum(t0[j]['policy']==t1[j]['policy'] for j in t0),
                 min_leave1=drop.min(),max_leave1=drop.max(),min_leave2=drop2.min(),max_leave2=drop2.max()))
    check(d<1e-9,'inconsistent 07')
    for n,v in [('frontier_daily',daily),('frontier_summary',summary),('frontier_opportunities',all_scores),('frontier_shifts',cohort)]:
        write(n,v)
    print('Max absolute mismatch, check 07',d)
    for row in summary[:4]:print(row['model'],{k:round(row[k],3) for k in ('utility','regret','floor','selection')})
if __name__=='__main__':run()
