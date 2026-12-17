"""Retrieve water only after rechecking electrical inputs and constructing actions."""
from score import (HERE,ROOT,rows,check,sha,np,water,perf,candidates,load,itertools,dt,json)
from collections import Counter
import csv
OUT=HERE/'resolution'
def save(name,data):
    with (OUT/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)
def readback():
    obj=json.loads((OUT/'lock.json').read_bytes())
    check(obj['script']==sha(HERE/'resolution.py') and obj['protocol']==sha(ROOT/'protocols/11_resolution.md'),'record')
    for k,h in obj['files'].items():check(sha(OUT/k)==h,'input mismatch '+k)
    _,names,z,_=load();fields=rows(OUT/'features.csv')
    source=rows(OUT/'dates.csv')
    dates=sorted(set(r['date'] for r in source))
    check(len(dates)==15,'dates')
    models=['B','K','Z','ZK','upper']
    actions={};loss={}
    for w,mode in itertools.product([4,2,1],['block','point']):
        def subset(data):return [r for r in data if int(r['width'])==w and r['readout']==mode]
        f=subset(fields);d=subset(source)
        check(len(d)==60 and np.array_equal(z,[float(r['depth_m']) for r in f]),'support')
        top=[float(r['top']) for r in f]
        for m in models:
            a=sorted([r for r in d if r['model']==m],key=lambda r:r['date'])
            if m=='upper':
                matrix=[top]*15;loss[w,mode,m]=''
            else:
                check([r['date'] for r in a]==dates,'date order')
                matrix=[[float(r[n]) for n in names] for r in a]
                loss[w,mode,m]=float(np.mean([float(r['mdae']) for r in a]))
            for k,prec in [(1,8),(2,8),(4,8),(2,4),(2,6),(2,10),(2,12),(2,None)]:
                actions[w,mode,m,k,prec]=[tuple(candidates(x,k,prec)) for x in matrix]
    save('actions.csv',[dict(width=w,readout=mode,model=m,k=k,precision='raw' if prec is None else prec,
         date=date,sets=json.dumps(sets,default=int,separators=(',',':'))) for (w,mode,m,k,prec),acts in actions.items()
         for date,sets in zip(dates,acts,strict=True)])
    return dates,names,actions,loss
def run():
    dates,names,actions,loss=readback()
    wdata=water(names)
    base=np.nanmedian(np.vstack([v for t,v in wdata.items() if dt.date(2002,7,11)<=t<=dt.date(2002,7,15)]),axis=0)
    Y=[np.maximum(0,np.nanmedian(wdata[dt.date.fromisoformat(d)+dt.timedelta(days=1)],axis=0)-base) for d in dates]
    check(np.isfinite(Y).all(),'daily values')
    def score(a):
        return np.array([perf(s,y)[1] for s,y in zip(a,Y,strict=True)])
    values={key:score(a) for key,a in actions.items()}
    gold=rows(HERE/'water_score/frontier_summary.csv')
    out=[];daily=[];dev=[]
    for key,a in actions.items():
        w,mode,m,k,d=key;r=values[key]
        upper=values[w,mode,'upper',k,d];K=values[w,mode,'K',k,d]
        first=score([a[0]]*len(a))
        pre='raw' if d is None else d
        info=dict(width=w,readout=mode,model=m,k=k,precision=pre)
        dist=Counter(a)
        out.append(dict(**info,mdae=loss[w,mode,m],regret=np.mean(r),repeat_first=np.mean(first),
                    K_minus_model=np.mean(K-r),upper_minus_model=np.mean(upper-r),better_than_upper=np.sum(upper>r+1.e-8),
                    tied_with_upper=np.sum(abs(upper-r)<1.e-8),worse_than_upper=np.sum(upper<r-1.e-8),
                    distinct=len(dist),most_days=max(dist.values()),change_from_8=sum(x!=y for x,y in zip(a,actions[w,mode,m,k,8]))))
        if d==8:
            daily.extend(dict(**info,date=t,regret=x,upper=v,first=b) for t,x,v,b in zip(dates,r,upper,first,strict=True))
            if w==4 and mode=='block' and m!='upper':
                g,=[x for x in gold if x['model']==m and x['variant']=={1:'budget1',2:'primary',4:'budget4'}[k]]
                dev.append(abs(float(g['regret'])-np.mean(r)))
    check(len(dev)==12 and max(dev)<1.e-9,'inconsistent reference scores')
    save('scores.csv',out);save('daily.csv',daily)
    cols=['width','readout','model','mdae','regret','repeat_first','K_minus_model','upper_minus_model','distinct']
    for r in out:
        if r['k']==2 and r['precision']==8:
            print(*(round(r[k],4) if isinstance(r[k],float) else r[k] for k in cols))
    summary=dict(lock=sha(OUT/'lock.json'),script=sha(HERE/'score_resolution.py'),n_compared=len(dev),
        peak_difference=max(dev),rows=len(out),daily=len(daily),
        generated={k:sha(OUT/k) for k in ('actions.csv','scores.csv','daily.csv')})
    (OUT/'checks.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run()
