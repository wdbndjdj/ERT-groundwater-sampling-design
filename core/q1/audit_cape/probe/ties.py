"""Supplementary audit of tied geometric rankings at selection boundaries."""
from replay import HERE,G,Refit,restriction,plan,HALVES,BANDS,BUDGETS,PUMP,KNOWN,NONE,votes,score
from itertools import combinations
from hashlib import sha256
import numpy as np
import pandas as pd
import json,math

def check():
    assert sha256((HERE/'TIES.md').read_bytes()).hexdigest()==(HERE/'TIES.sha256').read_text().split()[0]
    d,_,_=restriction();out=[]
    with np.load(G/'operators'/'primary.npz') as a: depth=a['xyz'][d.q,2]
    for tag in ['primary','R5','refined','no_OE']:
        op='refined' if tag=='refined' else 'primary'
        with np.load(G/'operators'/(op+'.npz')) as f:d.S=f['S']
        fit=Refit(d)
        sep=np.round(abs(fit.phys[:,KNOWN+2]-fit.phys[:,PUMP+2]),12)
        for name,(day,phase,flag) in d.meta.items():
            ok=d.eligible[name,'R5' if tag=='R5' else 'fixed']
            sets=list(plan(d,ok,depth,tag in ('R5','primary')))
            tr=sets[0][1]
            pool=np.flatnonzero(ok&(d.well<=2).all(1))
            pred=np.full((len(ok),3),np.nan)
            pred[pool]=fit.run(tr,pool,[NONE,KNOWN,PUMP],d.y[name][tr],aux=tag!='no_OE')[0]
            for i,_,pr,ts in sets:
                y=d.y[name][pr]
                margin=abs(pred[pr,2]-y)-abs(pred[pr,1]-y)
                prepared=[]
                for label in BUDGETS:
                    n=len(pr) if label=='all' else int(label)
                    if n>len(pr):continue
                    key=np.sort(sep[pr])[-n]
                    sure=np.flatnonzero(sep[pr]>key);cut=np.flatnonzero(sep[pr]==key)
                    needed=n-len(sure)
                    ways=math.comb(len(cut),needed)
                    assert 0<ways<10000
                    base=margin[sure].sum()
                    vals=np.array([(base+margin[list(z)].sum())/n for z in combinations(cut,needed)])
                    prob=np.stack([votes(vals[:1]),votes(vals[-1:]),votes(vals)])
                    prepared.append((label,n,ways,key,needed,cut,prob))
                # No scoring until each alternative's vote is frozen.
                losses,values=score(pred[ts],d.y[name][ts])
                for label,n,ways,key,needed,cut,prob in prepared:
                    err=prob@values
                    ids=dict(variant=tag,survey=name,day=day,phase=phase,flag=flag,
                             design='cross' if i<2 else 'single' if i<4 else 'band',direction=(HALVES+BANDS)[i],
                             budget=label,quota=n,ways=ways,boundary=key,at_boundary=len(cut),needed=needed,
                             tied_keys=','.join(map(str,pr[cut]+1)),changed_vote=int(not np.array_equal(prob[0],prob[1])))
                    for j,m in enumerate(['low','high','average']):
                        ids['MAE_'+m]=err[j];ids['gain_'+m]=losses['MAE_mid']-err[j]
                    out.append(ids)
    rows=pd.DataFrame(out)
    keys=['variant','survey','direction','budget']
    original=pd.read_csv(HERE/'scores.csv').query('rule=="separation" and available==1')
    matched=rows.merge(original[keys+['MAE_rule']],on=keys,validate='one_to_one')
    assert len(rows)==len(matched)==len(original)
    diff=float((matched.MAE_low-matched.MAE_rule).abs().max());assert diff<1e-9
    rows.to_csv(HERE/'tie_choices.csv',index=False)
    valid=rows[rows.flag==0]
    vals=['gain_low','gain_high','gain_average','MAE_low','MAE_high','MAE_average','changed_vote']
    for extra,prefix in [([],''),(['direction'],'direction_')]:
        by=['variant','design','budget','phase']+extra
        day=valid.groupby(by+['day'])[vals].mean()
        phase=day.groupby(by).mean().reset_index()
        if not extra:
            ok=pd.read_csv(HERE/'phases.csv').query('rule=="separation" and available==1')
            phase=phase.merge(ok[by],on=by,validate='one_to_one')
        phase.to_csv(HERE/(prefix+'tie_summary.csv'),index=False)
    r=dict(replayed=len(rows),max_choices=int(rows.ways.max()),with_numbering_freedom=int((rows.ways>1).sum()),
           changed_votes=int(rows.changed_vote.sum()),matching_error=diff)
    (HERE/'tie_checks.json').write_text(json.dumps(r,indent=2),encoding='utf-8')
    print(r)
if __name__=='__main__':check()
