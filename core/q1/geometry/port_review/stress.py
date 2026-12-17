"""Post-outcome, no fitting. Independent port actions, water scores and date-weight envelopes."""
import csv, datetime as dt, hashlib, itertools, json, math, os, statistics as st, warnings
from collections import defaultdict,Counter
from pathlib import Path
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[v]='1'
import numpy as np
from scipy.optimize import linprog, OptimizeWarning

HERE=Path(__file__).resolve().parent; Q=HERE.parents[1]
S=Q/'sampling'; D=S/'depth'; W=S/'water_score'; T=Q/'external_na/derived/water.csv'
tol=1.e-8
sources={}
def file(p):
    b=p.read_bytes();sources[p.relative_to(Q).as_posix()]=hashlib.sha256(b).hexdigest()
    return b.decode('utf-8-sig')
def rows(p):return list(csv.DictReader(file(p).splitlines()))
def save(name,items):
    with (HERE/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(items[0]),lineterminator='\n');w.writeheader();w.writerows(items)
def seal():
    assert hashlib.sha256((HERE/'SCOPE.md').read_bytes()).hexdigest()==file(HERE/'SCOPE.sha256').split()[0]
    file(HERE/'SCOPE.md');file(HERE/'stress.py')
    for i in range(7,11):
        root=Q/'protocols';key,name=file(root/f'{i:02d}.sha256').split()
        file(root/name);assert sources['protocols/'+name]==key
    for name,fn in (('electrical','rank.py'),('depth','depth.py')):
        lock=json.loads(file(S/name/'lock.json'))
        file(S/fn);assert sources['sampling/'+fn]==lock['script']
        for f,sha in lock['files'].items():
            file(S/name/f);assert sources['sampling/'+name+'/'+f]==sha
    for name in ('score.py','frontier.py','alignment.py'):file(S/name)

def action(s,k):
    # Directly maximize every k-subset sum on integer scores; no tie-breaking.
    v=[int(round(x*1.e8)) for x in s]
    scores={q:sum(v[i] for i in q) for q in itertools.combinations(range(len(s)),k)}
    high=max(scores.values())
    return tuple(q for q in scores if scores[q]==high)

def risk(y,sets):
    return max(y)-st.mean(max(y[i] for i in q) for q in sets)

def lp(d,goal=None):
    # Variables: simplex weights, then absolute deviations from equal masses.
    n=len(d);a=np.ones(n)/n;I=np.eye(n);ones=np.ones(n);zeros=np.zeros(n)
    c=np.r_[zeros,ones*.5];ineq=np.block([[I,-I],[-I,-I]]);caps=np.r_[a,-a]
    eq=np.array([np.r_[ones,zeros],np.r_[d,zeros]]);rhs=np.array([1.,0.])
    if goal is not None:
        ineq=np.vstack([ineq,c]);caps=np.r_[caps,goal];c=eq[1];eq=eq[:1];rhs=rhs[:1]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        result=linprog(c,ineq,caps,eq,rhs,method='highs',options={'threads':1})
    assert result.success
    return result.fun

def weights(d,dates):
    n=len(d);v=np.array(d);assert min(d)<0<max(d)
    # At every breakpoint, move mass from the largest remaining value to the smallest.
    endpoints=[]
    for s in (1,-1):
        z=s*v;floor=z.min();desc=np.sort(z)[::-1]
        line=z.mean()-np.r_[0.,np.cumsum(desc[:-1]-floor)]/n
        for j,u in enumerate(line):assert abs(u-lp(z,j/n))<tol
        endpoints.append(s*line)
    # The sign in the original date-weighted mean may already be negative.
    s=1 if v.sum()>0 else -1;z=s*v;ix=np.argsort(-z,kind='stable');j=np.argmin(z)
    w=np.full(n,1/n);cost=0.
    for i in ix:
        if w@z<1.e-12:break
        move=min(w[i],(w@z)/(z[i]-z[j]))
        w[i]-=move;w[j]+=move;cost+=move
    assert abs(cost-lp(v))<tol and abs(.5*sum(abs(w-1/n))-cost)<tol and abs(w@v)<tol
    ratio=sum(z[z>0])/(-sum(z[z<0]))
    assert abs(z@np.where(z<0,ratio,1.))<tol
    transfers={t.isoformat():float(v0-1/n) for t,v0 in zip(dates,w) if abs(v0-1/n)>tol}
    return float(cost),float(ratio),transfers,endpoints

def removals(v,dates):
    n=len(v);sense=1 if sum(v)>0 else -1;loss=sense*np.array(v);ordered=sorted(loss,reverse=True)
    data=[]
    for k in range(1,n):
        scores=np.array([(sum(loss)-sum(loss[i:i+k]))/(n-k) for i in range(n-k+1)])
        calendar=[i for i in range(len(scores)) if (dates[i+k-1]-dates[i]).days==k-1]
        anydrop=(sum(loss)-sum(ordered[:k]))/(n-k)
        assert anydrop<=scores.min()+tol
        data.append(dict(omitted=k,minimum_ordered=float(min(sense*scores)),maximum_ordered=float(max(sense*scores)),
            minimum_calendar=float(min(sense*scores[calendar])) if calendar else '',
            maximum_calendar=float(max(sense*scores[calendar])) if calendar else '',
            arbitrary_adverse=float(sense*anydrop),ordered_flip_count=int(sum(scores< -tol)),
            calendar_flip_count=int(sum(scores[calendar]< -tol)),
            flip_start_dates=' '.join(dates[i].isoformat() for i in np.flatnonzero(scores< -tol))))
    return data

def hull(points):
    # Integer convex hull of pair sums. The sector width is the exterior angle.
    def sub(a,b):return (a[0]-b[0],a[1]-b[1])
    def cross(a,b):return a[0]*b[1]-a[1]*b[0]
    def chain(a):
        out=[]
        for p in a:
            while len(out)>1 and cross(sub(out[-1],out[-2]),sub(p,out[-1]))<=0:out.pop()
            out.append(p)
        return out[:-1]
    keys=sorted(set(points));V=chain(keys)+chain(keys[::-1]);result={}
    for i,p in enumerate(V):
        u=sub(p,V[i-1]);v=sub(V[(i+1)%len(V)],p)
        result[p]=math.degrees(math.atan2(cross(u,v),u[0]*v[0]+u[1]*v[1]))
    assert abs(sum(result.values())-360)<tol
    return result

def actions_from_hull(features,k):
    # Independent of the pairwise port-direction sweep: work with exposed
    # faces of the k-subset sum hull, keeping multiplicities at every point.
    xy=[tuple(int(round(1.e8*float(r[c]))) for c in ('z1','z2')) for r in features]
    P={q:tuple(sum(xy[i][j] for i in q) for j in (0,1)) for q in itertools.combinations(range(len(xy)),k)}
    V=list(hull(P.values()))
    def face(v):
        val={q:a*v[0]+b*v[1] for q,(a,b) in P.items()};peak=max(val.values())
        return tuple(q for q in val if val[q]==peak)
    full={tuple(P)};normals={(1,0),(0,1)}
    for a,b in zip(V,V[1:]+V[:1]):
        normal=b[1]-a[1],a[0]-b[0]
        full.add(face(normal));full.add(tuple(q for q in P if P[q]==a))
        if min(normal)>=0:normals.add(normal)
    rays=sorted(normals,key=lambda v:math.atan2(v[1],v[0]))
    positive={tuple(P),*(face(n) for n in rays)}
    for a,b in zip(rays,rays[1:]):
        positive.add(face((a[0]+b[0],a[1]+b[1])))
    declared={int(r['policy']):tuple(tuple(q) for q in json.loads(r['sets'])) for r in rows(D/'catalogue.csv') if int(r['k'])==k}
    intended={declared[int(r['policy'])] for r in rows(W/'angles.csv') if int(r['k'])==k and int(r['nonnegative'])}
    assert full==set(declared.values()) and positive==intended
    return dict(one={tuple(P),face((1,1)),face((-1,-1))},one_positive={tuple(P),face((1,1))},
                two=full,two_positive=positive)

def geometry(features,primary,Y):
    xy=[tuple(int(round(1.e8*float(r[c]))) for c in ('z1','z2')) for r in features]
    P={q:tuple(xy[q[0]][j]+xy[q[1]][j] for j in (0,1)) for q in itertools.combinations(range(13),2)}
    V=hull(P.values());V2=hull([(2*a,b) for a,b in P.values()])
    best=max(map(sum,P.values()))
    top=[q for q in P if sum(P[q])==best]
    assert len(V)==5 and len(set(P.values()))==21 and len(top)==6
    assert all(tuple(top)==act['K'] for act in primary)
    fixed=primary[0]['Z'][0];p=P[fixed];assert fixed==(2,3)
    assert all(a['Z']==(fixed,) for a in primary[:-1]) and primary[-1]['Z']!=(fixed,)
    assert all(abs(risk(y,[fixed])-risk(y,a['Z']))<tol for a,y in zip(primary,Y))
    agg=lambda q:st.mean(risk(y,[q]) for y in Y)
    values=[dict(pair_m='+'.join(features[j]['depth_m'] for j in q),regret=agg(q)) for q in top]
    assert abs(min(agg(q) for q in P)-min(a['regret'] for a in values))<tol
    assert abs(st.mean(a['regret'] for a in values)-st.mean(risk(y,top) for y in Y))<tol
    save('fixed_completions.csv',values)
    assert abs(V[p]-133.88814287522862)<tol
    return dict(pairs=len(P),points=len(set(P.values())),vertices=len(V),top_multiplicities=
        [sum(P[q]==a for q in top) for a in sorted(set(P[q] for q in top))],
        number_repeating_first_Z=sum(a['Z']==primary[0]['Z'] for a in primary),
        fixed_first_Z_utility_equivalent_dates=len(Y),sector=V[p],sector_after_rescaling_upper=V2[2*p[0],p[1]])

def main():
    seal()
    features=rows(D/'features.csv');names=[r['port'] for r in features]
    classes={k:actions_from_hull(features,k) for k in (1,2,4)}
    daily={(dt.date.fromisoformat(r['date']),r['model']):r for r in rows(D/'dates.csv')}
    dates=sorted(set(t for t,m in daily));assert len(dates)==15
    sets={(dt.date.fromisoformat(r['date']),r['model'],int(r['k'])):json.loads(r['sets']) for r in rows(D/'actions.csv')}
    # Freeze every candidate electrical action before opening water.
    chosen={(t,m,k):action([float(r[p]) for p in names],k) for (t,m),r in daily.items() for k in (1,2,4)}
    assert len(sets)==len(chosen)==180 and all([list(x) for x in chosen[q]]==sets[q] for q in sets)
    data=defaultdict(list);pre=[]
    for r in rows(T):
        t=dt.date.fromisoformat(r['nominal_datetime'][:10]);data[t].append(r)
        if dt.date(2002,7,11)<=t<=dt.date(2002,7,15):pre.append(r)
    audit=json.loads(file(W/'checks.json'));assert audit['water']==sources[T.relative_to(Q).as_posix()]
    def col(A,p):return [float(r[p]) for r in A if r[p] and math.isfinite(float(r[p]))]
    def vector(A,f):return np.array([f(col(A,p)) for p in names])
    by={(r['variant'],r['date'],r['model']):r for r in rows(W/'frontier_daily.csv')}
    controls={(r['variant'],r['decision'],r['model']):r for r in rows(W/'daily.csv')}
    blocks=[];summary=[];bounds=[];details={};errors=[];matched=0
    floor_count=0
    for case in audit['cases']:
        k={'budget1':1,'budget4':4}.get(case,2)
        f=st.mean if case=='means' else st.median;base=vector(pre,f)
        act=[];Y=[];days=[];targets=[];outcomes=defaultdict(list)
        for t in dates:
            t1=t+dt.timedelta(days=int(case!='same_day'))
            if t==dates[0] and case=='omit_day0':continue
            if min(len(col(data[t1],p)) for p in names)<(3 if case=='min3' else 1):continue
            y=vector(data[t1],f)-base
            if case!='signed':y=np.maximum(0,y)
            options={m:chosen[t,m,k] for m in ('B','K','Z','ZK')}
            options['persistence']=action(vector(data[t],f)-base,k)
            for m,q in options.items():
                ref=(controls if m=='persistence' else by)[case,t.isoformat(),m]
                u=risk(y,q)
                assert t1.isoformat()==ref['target']
                errors.extend((abs(u-float(ref['regret'])),abs(max(y)-u-float(ref['utility']))))
                outcomes[m].append(float(u));matched+=1
            act.append(options);days.append(t);targets.append(t1);Y.append(y)
        K,Z=outcomes['K'],outcomes['Z'];d=np.subtract(K,Z);n=len(d)
        cost,ratio,witness,interval=weights(d,days)
        for i,(lo,hi) in enumerate(zip(*interval)):
            bounds.append(dict(variant=case,tv=i/n,lower=lo,upper=hi))
        entries=removals(d,days)
        blocks.extend(dict(variant=case,**r) for r in entries)
        summary.append(dict(variant=case,n=n,mean_K=st.mean(K),mean_Z=st.mean(Z),mean_gain=st.mean(d),
            median_K=st.median(K),median_Z=st.median(Z),median_paired=st.median(d),
            wins=sum(d>tol),losses=sum(d< -tol),ties=sum(abs(d)<=tol),tv_zero=cost,ratio_zero=ratio,
            delete_any=next(r['omitted'] for r in entries if r['arbitrary_adverse']*sum(d)<-tol),
            delete_ordered=next(r['omitted'] for r in entries if r['ordered_flip_count']),
            delete_consecutive=next(r['omitted'] for r in entries if r['calendar_flip_count']),
            repeat_first_Z=st.mean(risk(y,act[0]['Z']) for y in Y),persistence=st.mean(outcomes['persistence'])))
        details[case]=dict(tv_transfer_by_decision_date=witness)
        for row in rows(W/'signs.csv'):
            if row['variant']!=case:continue
            family=classes[k][row['family']]
            regrets=np.array([[risk(y,q) for y in Y] for q in family])
            assert len(family)==int(row['count'])
            assert abs(regrets.min(0).mean()-float(row['best_individual']))<tol
            assert abs(regrets.mean(1).min()-float(row['best_constant']))<tol
            floor_count+=1
        if case=='primary':
            details[case].update(geometry(features,act,Y))
            assert all(a['Z'] in classes[k]['two_positive'] for a in act)
            assert all(len(col(pre,p))==5 for p in names)
            readings=[min(len(col(data[t],p)) for p in names) for t in targets]
            details[case].update(pre_reference_counts=dict(Counter(r['nominal_datetime'][:10] for r in pre)),
                range_daily_minimum_counts=[min(readings),max(readings)],
                winning_targets=[t.isoformat() for t,x in zip(targets,d) if x>tol],
                observed_Z_two_port_actions_have_nonnegative_representation=True)
            shifts=[st.mean(risk(y,act[(j-i)%n]['persistence']) for j,y in enumerate(Y)) for i in range(n)]
            refs=[r for r in rows(W/'shifts.csv') if r['variant']==case and r['model']=='persistence']
            for r in refs:assert abs(float(r['regret'])-shifts[int(r['offset'])])<tol
            overlap=sum(days[(i+1)%n]==t for i,t in enumerate(targets))
            phase=[]
            for lab in ('near','passage','late','all'):
                idx=[i for i,t in enumerate(days) if lab=='all' or daily[t,'K']['phase']==lab]
                g=[float(daily[days[i],'K']['mdae'])-float(daily[days[i],'Z']['mdae']) for i in idx]
                phase.append(dict(phase=lab,dates=len(idx),electrical_K_minus_Z=st.mean(g),
                    water_K_minus_Z=st.mean(d[idx]),electrical_only_wins=sum(v>0 and d[i]<=tol for i,v in zip(idx,g)),
                    opposite_strict=sum(v*d[i]<-tol for i,v in zip(idx,g))))
            save('phase_diagnostic.csv',phase)
            details[case].update(offset_14_leaks_target_dates=overlap,offset_14_regret=shifts[14],
                gain_over_five_winning_dates=sum(d[d>tol]),gain_over_losing_dates=sum(d[d< -tol]))
        if case=='same_day':assert max(outcomes['persistence'])==0.
    assert max(errors)<tol and matched==595 and floor_count==16
    save('sensitivity.csv',summary);save('block_extrema.csv',blocks);save('tv_frontier.csv',bounds)
    audit=dict(cases=details,checked_scores=matched,max_score_error=max(errors),lp_checks=2*len(bounds)+len(summary),
               hull_classes={k:{m:len(h) for m,h in c.items()} for k,c in classes.items()},floor_checks=floor_count,
               sha256=sources)
    (HERE/'checks.json').write_text(json.dumps(audit,indent=2,default=lambda x:x.item())+'\n',encoding='utf8')
    print(summary[0],details['primary'],dict(matched=matched,error=max(errors)))
if __name__=='__main__':main()
