"""Retrospective exact finite audit, Python standard library; no refitting."""
import csv, datetime as dt, hashlib, itertools as it, json, math
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from statistics import median

H=Path(__file__).resolve().parent; Q=H.parents[1]; D=Q/'sampling/depth'; W=Q/'sampling/water_score'
ks=(1,2,4); models=('K','Z','ZK'); n=15; hashes={}
def read(p):
    raw=p.read_bytes(); hashes[p.relative_to(Q).as_posix()]=hashlib.sha256(raw).hexdigest()
    return raw.decode('utf-8-sig')
def rows(p):return list(csv.DictReader(read(p).splitlines()))
def save(name,rr):
    with (H/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(rr[0]),lineterminator='\n');w.writeheader();w.writerows(rr)
def check(p,sha):
    txt=read(p);assert hashes[p.relative_to(Q).as_posix()]==sha;return txt
def pack(r):return tuple(tuple(q) for q in json.loads(r['sets']))
def rnd(x,p):return x if p is None else round(x,p)
def order(v):return tuple(sorted(set(v)).index(x) for x in v)
def top(v,k):
    cut=sorted(v,reverse=True)[k-1];a=tuple(i for i,x in enumerate(v) if x>cut)
    b=[i for i,x in enumerate(v) if x==cut]
    return tuple(sorted(tuple(sorted(a+s)) for s in it.combinations(b,k-len(a))))
def joint(v):return tuple(top(v,k) for k in ks)
def primitive(x,y):
    g=math.gcd(x,y);return x//g,y//g
def sum_hull(points):
    def half(seq):
        out=[]
        for c,d in seq:
            while len(out)>1:
                (x,y),(a,b)=out[-2:]
                if (a-x)*(d-b)>(c-a)*(b-y):break
                out.pop()
            out.append((c,d))
        return out[:-1]
    # Integer Minkowski sum. Restore labelled multiplicities when scoring each face.
    sums=[{q:tuple(map(sum,zip(*(points[i] for i in q)))) for q in it.combinations(range(len(points)),k)} for k in ks]
    pools=[set(r.values()) for r in sums]
    grid=sorted({tuple(map(sum,zip(*p))) for p in it.product(*pools)})
    V=half(grid)+half(grid[::-1])
    edges=[(d-b,a-c) for (a,b),(c,d) in zip(V,V[1:]+V[:1])]
    inside=[(a+c,b+d) for (a,b),(c,d) in zip(edges,edges[1:]+edges[:1])]
    def face(S,v):
        scores={q:x*v[0]+y*v[1] for q,(x,y) in S.items()};peak=max(scores.values())
        return tuple(q for q,s in scores.items() if s==peak)
    laws={tuple(face(S,v) for S in sums) for v in edges+inside+[(0,0)]}
    assert len(laws)==2*len(V)+1
    return laws,dict(subset_points=list(map(len,pools)),vertices=len(V),edges=len(edges))

if not __debug__:raise RuntimeError('Run without optimization so numerical checks are active.')
read(H/'fixed.py')
for j in ('07','09','10'):
    h,p=read(Q/f'protocols/{j}.sha256').split();check(Q/'protocols'/p,h)
lock=json.loads(read(D/'lock.json'));check(D.parent/'depth.py',lock['script'])
for p,h in lock['files'].items():check(D/p,h)
ft=rows(D/'features.csv');ports=[r['port'] for r in ft];N=len(ports);assert N==13
h=[F(r['unsplit']) for r in ft]
xy=[tuple(round(F(r[j])*10**8) for j in ('z1','z2')) for r in ft]
assert [sum(v) for v in xy]==[round(x*10**8) for x in h]
X={(r['model'],dt.date.fromisoformat(r['date'])):tuple(F(r[p]) for p in ports) for r in rows(D/'dates.csv')}
dates=sorted({t for m,t in X});assert len(dates)==n
T=[d+dt.timedelta(days=1) for d in dates]
sealed={(r['model'],dt.date.fromisoformat(r['date']),int(r['k'])):pack(r) for r in rows(D/'actions.csv')}
A={m:[tuple(sealed[m,t,k] for k in ks) for t in dates] for m in models}
assert all(joint([round(z,8) for z in x])==tuple(sealed[m,t,k] for k in ks) for (m,t),x in X.items())
assert len(sealed)==180

# One shared direction across all budgets. Sweep the exact rays and open sectors.
def policy(u,v):return joint([a*u+b*v for a,b in xy])
rays={(1,0),(0,1),(-1,0),(0,-1)}
for (x,y),(a,b) in it.permutations(set(xy),2):rays.add(primitive(b-y,x-a))
rays=sorted(rays,key=lambda r:math.atan2(r[1],r[0]));dirs=rays+[(0,0)]
for (a,b),(x,y) in zip(rays,rays[1:]+rays[:1]):
    assert a*y>b*x
    dirs.append(primitive(a+x,b+y))
catalog={policy(*v) for v in dirs};positive={policy(*v) for v in dirs if min(v)>=0}
separate,hull_stats=sum_hull(xy);assert separate==catalog
assert all(q in catalog for m in A for q in A[m])
for i,k in enumerate(ks):
    assert {q[i] for q in catalog}=={pack(r) for r in rows(D/'catalogue.csv') if int(r['k'])==k}
upper=policy(1,0);lower=policy(0,1);G=(2,3,4,5)
assert all(q==policy(1,1) for q in A['K'])
assert upper==(((2,),(3,)),((2,3),),((0,1,2,3),))
# Upper and shallow groups must beat all remaining groups in this order.
low=F(xy[0][0]-xy[2][0],xy[2][1]);high=F(xy[0][0]-xy[4][0],xy[4][1])
assert all((policy(a,b)==upper)==(a>0 and low<F(b,a)<high) for a,b in dirs)
weak=[v for v in it.product(range(4),repeat=4) if set(v)==set(range(max(v)+1))]
def refine(v):return joint([v[G.index(i)] if i in G else -1 for i in range(N)])
families={'K_strict':{refine(v) for v in weak if len(set(v))==4},
          'K_weak':{refine(v) for v in weak},'two':catalog,'two_positive':positive}
assert (len(weak),len(catalog),len(positive))==(75,21,10)
assert len(families['K_weak'])==39 and len(families['K_strict'])==12
assert sum(all(refine(v)[i]==upper[i] for i in (0,1)) for v in weak)==3
assert sum(refine(v)[1]==upper[1] for v in weak)==9

# Distinguish rounding fitted scores from rounding the fixed unsplit feature.
precision=[];counts={}
for m in models:
    raw=[X[m,t] for t in dates]
    counts[m]=dict(raw_orders=len({order(x) for x in raw}),same_as_unsplit=sum(order(x)==order(h) for x in raw))
    for p in (2,4,6,8,10,12,14,None):
        fit=[joint([rnd(x,p) for x in v]) for v in raw];ref=joint([rnd(x,p) for x in h])
        for i,k in enumerate(ks):
            precision.append(dict(model=m,k=k,decimals=p or 'raw',actions=len({q[i] for q in fit}),
                changed_vs_8=sum(x[i]!=y[i] for x,y in zip(fit,A[m])),
                equal_unsplit_feature=sum(x[i]==ref[i] for x in fit),unsplit_completions=len(ref[i])))
assert counts['K']['same_as_unsplit']==15
gap=h[4]-h[2];assert 0<gap<F(1,10**12)
for v in (-1,0,1):
    a=h.copy()
    for i in G:a[i]=F(1)-F(1,10**9)+(v if i<4 else -v)*F(1,10**10)
    assert all(round(x,8)==round(y,8) for x,y in zip(a,h))
    assert top(a,2)==({-1:((4,5),),0:policy(1,1)[1],1:((2,3),)}[v])
assert len(top(h,2))==1 and top(h,2)==((4,5),)
assert top([F(r['z1']) for r in ft],4)==upper[2]

# Open the water table only after constructing all action families.
raw=defaultdict(list);audit=json.loads(read(W/'checks.json'))
data=check(Q/'external_na/derived/water.csv',audit['water'])
for r in csv.DictReader(data.splitlines()):raw[dt.date.fromisoformat(r['nominal_datetime'][:10])].append(r)
def med(a):return [median([F(r[p]) for r in a if r[p]]) for p in ports]
base=med([r for d,rr in raw.items() if '2002-07-11'<=d.isoformat()<='2002-07-15' for r in rr])
Y=[tuple(x-b for x,b in zip(med(raw[t]),base)) for t in T]
@lru_cache(None)
def util(q,signed=False):
    return tuple(max([y[i] for i in q]+([] if signed else [F(0)])) for y in Y)
@lru_cache(None)
def val(P,signed=False):
    return tuple(sum(v,F(0))/len(P) for v in zip(*(util(q,signed) for q in P)))
def daily(m,i,s=False):return tuple(val(P[i],s)[t] for t,P in enumerate(A[m]))
def regret(u,s=False):return sum(v-w for v,w in zip(util(tuple(range(N)),s),u))/n
prior={(r['variant'],r['model'],r['date']):r for r in rows(W/'frontier_daily.csv')}
comparisons=[];errors=[]
for m in models:
    for tag,i,s in [('budget1',0,False),('primary',1,False),('budget4',2,False),('signed',1,True)]:
        z=daily(m,i,s)
        for d,y,t in zip(dates,z,T):
            r=prior[tag,m,d.isoformat()];assert r['target']==t.isoformat()
            errors.append(abs(float(y)-float(r['utility'])))
        for axis,P in [('upper',upper),('lower',lower)]:
            u=val(P[i],s)
            comparisons.append(dict(model=m,k=ks[i],variant=tag,axis=axis,fit_regret=float(regret(z,s)),
               axis_regret=float(regret(u,s)),same_action=sum(q[i]==P[i] for q in A[m]),
               axis_better=sum(a>b for a,b in zip(u,z)),equal=sum(a==b for a,b in zip(u,z)),
               axis_worse=sum(a<b for a,b in zip(u,z)),mean_gain=float((sum(u)-sum(z))/n),
               changed_target_dates=' '.join(str(t) for t,a,b in zip(T,u,z) if a!=b)))
assert max(errors)<1e-9
assert all(val(upper[i])==daily('Z',i) for i in (0,1))
def contrasts(m,i,s=False):
    return {str(t):str(a-b) for t,a,b in zip(T,val(upper[i],s),daily(m,i,s)) if a!=b}
assert contrasts('Z',2)=={'2002-07-31':'5','2002-08-04':'16'}
assert contrasts('Z',1,True)=={'2002-08-04':'8'}
assert contrasts('ZK',1)=={'2002-07-17':'-4/3'}
assert contrasts('ZK',0)=={'2002-07-17':'-2/3'}
reference={(r['model'],int(r['k']),r['precision']):int(r['n_changed']) for r in rows(W/'precision.csv') if r['variant']!='signed'}
assert all(reference[r['model'],r['k'],str(r['decimals'])]==r['changed_vs_8'] for r in precision)

def cover(masks):
    # Minimum number of distinct rules whose exact-match date sets cover all dates.
    full=(1<<n)-1;reach={0}
    if any(not any(m&(1<<j) for m in masks) for j in range(n)):return None
    for j in range(1,n+1):
        nxt={a|b for a in reach for b in masks}
        if full in nxt:return j
        if nxt==reach:return None
        reach=nxt
def score(opts,obs,target):
    amax=umax=exact=weakly=means=0;masks=set()
    for Q0 in opts:
        v=tuple(zip(*(val(q) for q in Q0)))
        mask=sum(1<<j for j,(a,z) in enumerate(zip(v,target)) if a==z)
        masks.add(mask);amax=max(amax,obs.count(Q0));umax=max(umax,mask.bit_count())
        exact+=v==target;weakly+=all(x>=y for a,z in zip(v,target) for x,y in zip(a,z))
        means+=all(sum(a)==sum(z) for a,z in zip(zip(*v),zip(*target)))
    return dict(rules=len(opts),best_action_dates=amax,best_utility_dates=umax,
       exact_utility=exact,exact_means=means,never_worse=weakly,min_utility_rules=cover(masks))
matches=[]
for m in models:
    for idx in [(0,),(1,),(2,),(0,1),(0,1,2)]:
        select=lambda q:tuple(q[i] for i in idx)
        obs=[select(q) for q in A[m]];target=tuple(zip(*(daily(m,i) for i in idx)))
        groups={fam:{select(q) for q in R} for fam,R in families.items()}
        if len(idx)==1:groups['any_set']={((q,),) for q in it.combinations(range(N),ks[idx[0]])}
        for fam,opts in groups.items():
            matches.append(dict(model=m,k='+'.join(str(ks[i]) for i in idx),family=fam,
                realized_actions=len(set(obs)),**score(opts,obs,target)))
key={(r['model'],r['k'],r['family']):r for r in matches}
u=key['Z','1+2+4','two'];assert [u[c] for c in ('best_action_dates','best_utility_dates','never_worse','min_utility_rules')]==[11,13,1,2]
u=key['Z','4','any_set'];assert (u['exact_means'],u['exact_utility'],u['never_worse'])==(3,0,20)

# Exact certificates over all constant lotteries, not just the direction catalogue.
def residual(m,i,s=False):
    z=daily(m,i,s)
    return {q:tuple(x-y for x,y in zip(z,util(q,s))) for q in it.combinations(range(N),ks[i])}
def force(d,seq):
    log=[]
    for j in seq:
        lo=min(v[j] for v in d.values());hi=max(v[j] for v in d.values())
        assert lo>=0 or hi<=0
        d={q:v for q,v in d.items() if v[j]==0}
        log.append(dict(target=str(T[j]),sign='nonnegative' if lo>=0 else 'nonpositive',survivors=len(d)))
    return log,d
d=residual('Z',0);g={q:29*v[4]+94*v[5] for q,v in d.items()}
assert min(g.values())==0 and {q for q,w in g.items() if w==0}=={(2,),(3,)}
assert d[2,][4]!=0 and all(a==-b for a,b in zip(d[2,],d[3,]))
trace,left=force(residual('Z',1),(5,3,4));assert set(left)=={(2,3)} and not any(left[2,3])
d=residual('Z',2);assert len(d)==715 and min(16*v[11]-13*v[14] for v in d.values())==128
witness={4:19,5:1,10:1,11:8}
assert sum(witness.values())==29
err=max(abs(sum(w*d[1,2,3,j][i] for j,w in witness.items())) for i in range(n))/29
assert err==F(128,29)
other={}
for m,i,s,seq in [('Z',1,True,(5,14)),('ZK',0,False,(9,1,0)),('ZK',1,False,(5,9,1,0)),('ZK',2,False,(1,11,0,9))]:
    log,left=force(residual(m,i,s),seq);assert not left
    other[f'{m}_{ks[i]}'+('_signed' if s else '')]=log
summary=dict(raw_order=counts,unsplit_top_gap=str(gap),rays=len(rays),joint_distributions=len(catalog),sum_hull=hull_stats,
    nonnegative=len(positive),upper_open_ratio=[str(low),str(high)],weak_orders=len(weak),
    weak_joint_distributions=len(families['K_weak']),checked_actions=len(sealed),
    checked_utilities=len(errors),max_roundoff=max(errors),Z_k1_zero_face=[2,3],Z_k2_elimination=trace,
    Z_k4_minimax=str(err),Z_k4_fourth_port_weights=witness,other_infeasible=other,
    axis_minus_Z_four=contrasts('Z',2),axis_minus_Z_signed=contrasts('Z',1,True),
    axis_minus_ZK_two=contrasts('ZK',1),sha256=hashes)
save('comparisons.csv',comparisons);save('matching.csv',matches);save('resolution.csv',precision)
(H/'certificates.json').write_bytes((json.dumps(summary,indent=2)+'\n').encode())
print('Checked',len(sealed),'actions,',len(errors),'utilities,',len(matches),'comparisons; exact joint radius:',err)
