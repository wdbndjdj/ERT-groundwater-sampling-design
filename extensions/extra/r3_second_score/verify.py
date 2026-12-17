"""Pure Python verification for frozen R3 decisions, not an inversion reader.
python -I -B verify.py ACTIONS_JSON WATER_CSV [--table REF_CSV] [--out NEW_DIR]
All game bounds use exact arithmetic. No study libraries or LP solver needed.
"""
from argparse import ArgumentParser
from collections import defaultdict
from datetime import date
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from statistics import median
import csv, json

PORT = 'GNT RT BUT BKT WT O GY Y P GN R BU BK'.split()
DEPTH = '7.26 9.09 10.85 12.77 14.61 16.43 18.28 20.12 21.94 23.78 25.61 27.46 29.23'.split()
P = list(combinations(range(13), 2))
K = list(combinations(range(2, 6), 2))
# Sparse integer witnesses found separately, not assumed optima: score and rival mixture.
D = ({0:2,16:3,220:3,F('603.5'):9}, {(1,11):5,(2,11):1,(2,12):7,(3,11):4})
PROOFS = dict(date=D, subset=D, interpolate=D,
    balanced=({0:1,15:1,F('603.5'):1},{(1,11):9,(2,5):2,(5,11):1}),
    both_reversed=({1:2,185:4,F('235.5'):3,627:18},{(0,2):1,(2,3):24,(3,11):2}))

def need(ok, reason):
    if not ok:
        raise ValueError(str(reason))

def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def read_profiles(path):
    x = defaultdict(lambda: [[] for _ in PORT])
    for r in rows(path):
        for name,col in zip(PORT,x[r['nominal_datetime'][:10]]):
            if r['mls_'+name].strip():
                col.append(F(r['mls_'+name]))
    b = [[v for t in ('2002-07-11','2002-07-12','2002-07-15') for v in x[t][i]]
         for i in range(len(PORT))]
    need(all(len(c)==5 for c in b),'baseline coverage')
    return {d:[median(v)-median(z) for v,z in zip(a,b)] for d,a in x.items() if all(a)}

def label(p):
    return '/'.join(DEPTH[i] for i in p)

def hits(v,s):
    return sum(x>s for x in v)

def dominates(a,b,skip=-1):
    """Equal-weight empirical first-order dominance, via sorted samples."""
    sa,sb = [sorted(x for j,x in enumerate(v) if j!=skip) for v in (a,b)]
    return all(x>=y for x,y in zip(sa,sb))

def solve(name,obs,W):
    days=[r['day'] for r in obs]
    ts=[r['target'] for r in obs]
    n=len(ts)
    need(days==sorted(set(days)) and all((date.fromisoformat(t)-date.fromisoformat(d)).days==1
                                      for d,t in zip(days,ts)), 'calendar')
    need(all(len(r['actions'])==1 for r in obs),'non-deterministic archive: revise verifier')
    acts=[tuple(r['actions'][0]) for r in obs]
    need(all(p in P for p in acts),'illegal pair')
    y=[[max(F(0),v) for v in W[t]] for t in ts]
    grid=sorted({F(0)}|{v for row in y for v in row})
    cap=sum(max(row) for row in y)
    val={p:[max(r[p[0]],r[p[1]]) for r in y] for p in P}
    seq=[val[p][i] for i,p in enumerate(acts)]
    fixed={p:(cap-sum(v))/n for p,v in val.items()}
    pure=[p for p,v in val.items() if dominates(v,seq)]
    omissions={t:[label(p) for p,v in val.items() if dominates(v,seq,i)] for i,t in enumerate(ts)}
    omissions={t:l for t,l in omissions.items() if l}
    need(omissions,'no pure proof for one omission')
    # A retained-calendar dominator bounds every common score by 0; zero score attains 0.
    if pure:
        q,x = {grid[-1]:1},{pure[0]:1}
    else:
        q,x = PROOFS[name]
    need(set(q)<=set(grid) and set(x)<=set(P) and min([*q.values(),*x.values()])>0, 'support')
    def score(v):
        return sum(w*hits(v,s) for s,w in q.items())
    ours, theirs = score(seq), max(score(v) for v in val.values())
    lower=F(ours-theirs,n*sum(q.values()))
    ds=[]
    for s in grid:
        a=hits(seq,s)
        c={p:hits(v,s) for p,v in val.items()}
        ub=F(a*sum(x.values())-sum(x[p]*c[p] for p in x),n*sum(x.values()))
        ds.append(dict(setting=name,cutoff=s,archive_hits=a,targets=n,archive_cdf=F(n-a,n),
                       best_fixed_hits=max(c.values()),upper_margin=ub))
    need(lower==max(r['upper_margin'] for r in ds)>=0,'game certificate')
    one=max(F(r['archive_hits']-r['best_fixed_hits'],n) for r in ds)
    if name in ('date','subset','interpolate'):
        v=val[3,11]
        need(grid[-1]==997 and all(r['archive_hits']<r['best_fixed_hits'] for r in ds[:-1]),
             'strict deficit at every informative threshold')
        need([hits(seq,s) for s in (0,16,220,F('603.5'))]==[14,5,3,2], 'count witness')
        gaps=[(s,t,hits(seq,s)-hits(v,s)) for s,t in zip(grid,grid[1:]) if hits(seq,s)>hits(v,s)]
        need(gaps==[(F('603.5'),F(627),1)],'exceptional interval')
        need(omissions=={t:['12.77/27.46'] for t in ('2002-07-20','2002-07-21')},'pure witnesses')
        for t,a,b in [('2002-07-20',627,573),('2002-07-21',F('811.5'),F('603.5'))]:
            j=ts.index(t)
            need((seq[j],v[j])==(a,b), 'exceptional dates')
    # Separate checks of the comparison columns; not needed by the game.
    persistence=F(0)
    for i,d in enumerate(days):
        top=sorted(W[d],reverse=True)[:2]
        tied=[p for p in P if sorted((W[d][j] for j in p),reverse=True)==top]
        persistence+=sum(val[p][i] for p in tied)/len(tied)
    z=sum(val[(4,5) if d=='2002-08-03' else (2,3)][i] for i,d in enumerate(days))
    res=dict(setting=name,dates=n,files=sum(r['n'] for r in obs),distinct_laws=len(set(acts)),
             not_first=sum(a!=acts[0] for a in acts),ties=0,archive=(cap-sum(seq))/n,
             first=fixed[acts[0]],upper=fixed[2,3],K=sum(fixed[p] for p in K)/len(K),
             Z=(cap-z)/n,persistence=(cap-persistence)/n,best_fixed=min(fixed.values()),
             pure_dominators=len(pure),Gamma=lower,Gamma_omit_one=0)
    proof=dict(score={str(k):w for k,w in q.items()},schedule_numerator=ours,
               rival_max_numerator=theirs,score_denominator=n*sum(q.values()),
               opposing_weights={label(p):w for p,w in x.items()},opposing_total=sum(x.values()),
               single_cutoff=str(one),best_fixed_pairs=[label(p) for p in P if fixed[p]==min(fixed.values())],
               pure_full=[label(p) for p in pure],pure_after_one_omission=omissions)
    print(name,'shortfall',res['archive'],'Gamma',lower,'one cutoff',one,
          'Gamma1 0; omission dates with witness',len(omissions))
    return res,ds,proof

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('actions',type=Path); p.add_argument('water',type=Path)
    p.add_argument('--table',type=Path); p.add_argument('--out',type=Path)
    args=p.parse_args()
    a=json.loads(args.actions.read_bytes())
    need(set(a)==set(PROOFS)|{'reverse_sign','reverse_z'},'scenario inventory')
    W=read_profiles(args.water)
    summary,ecdf,proofs=[],[],{}
    for k in sorted(a):
        s,d,proofs[k]=solve(k,a[k],W)
        summary.append(s);ecdf.extend(d)
    # Use the reference CSV only now, never in any calculation.
    if args.table:
        ref=rows(args.table)
        need(len(ref)==len(a) and {r['setting'] for r in ref}==set(a),'summary coverage')
        for s in summary:
            r=next(r for r in ref if r['setting']==s['setting'])
            need(r.keys()==s.keys(),'summary fields')
            for k,v in s.items():
                z=format(float(v),'.9f') if isinstance(v,F) and k!='Gamma' else str(v)
                need(z==r[k],(s['setting'],k,z,r[k]))
        print('Matched',len(summary)*len(summary[0]),'cells of reference CSV.')
    if args.out:
        args.out.mkdir(parents=True,exist_ok=False)
        for key,seq in [('summary',summary),('ecdf',ecdf)]:
            with (args.out/(key+'.csv')).open('x',encoding='utf8',newline='') as f:
                w=csv.DictWriter(f,fieldnames=list(seq[0]),lineterminator='\n')
                w.writeheader();w.writerows(seq)
        (args.out/'proofs.json').write_text(json.dumps(proofs,indent=2)+'\n',encoding='utf8')
    for f in (args.actions,args.water,args.table):
        if f: print('SHA256',f.name,sha256(f.read_bytes()).hexdigest())

if __name__=='__main__':
    main()
