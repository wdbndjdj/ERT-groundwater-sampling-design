"""Record 11: exact direction classes and post-projection ties. Standard library."""
import csv,hashlib,itertools as it,json,math
from collections import Counter,defaultdict
from datetime import date,timedelta
from fractions import Fraction as F
from pathlib import Path

if not __debug__:raise RuntimeError('Run without -O; the checks use assertions.')
H=Path(__file__).resolve().parent; R=H.parents[2]/'sampling/resolution'
ks=(1,2,4);models=('B','K','Z','ZK','upper');hashes={}
def read(name):
    b=(R/name).read_bytes();hashes[name]=hashlib.sha256(b).hexdigest()
    return list(csv.DictReader(b.decode('utf-8-sig').splitlines()))
def save(name,rr):
    with (H/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(rr[0]),lineterminator='\n');w.writeheader();w.writerows(rr)
def group(r):return int(r['width']),r['readout']
def key(r):return group(r),r['model'],int(r['k']),r['precision']
def quant(v,p='8'):return [round(x*10**int(p)) for x in v] if p!='raw' else v
def levels(v):
    # Cumulative sets of ports, from highest level down.
    C=[frozenset()]
    for u in sorted(set(v),reverse=True):C.append(C[-1]|{j for j,x in enumerate(v) if x==u})
    return C
def laws(C,k,merge=False):
    r=next(i for i,B in enumerate(C) if len(B)>=k)
    for a in (range(r) if merge else [r-1]):
        for b in (range(r,len(C)) if merge else [r]):
            yield (C[b] if len(C[b])==k else C[a],C[b])
def rank(v,k):return next(laws(levels(v),k))
def unpack(r):
    k=int(r['k']);raw=json.loads(r['sets']);sets={frozenset(q) for q in raw}
    M=frozenset.intersection(*sets);B=frozenset.union(*sets)
    assert all(len(q)==k for q in sets) and len(raw)==len(sets)==math.comb(len(B-M),k-len(M))
    return M,B
def directions(P):
    rays={(1,0),(0,1),(-1,0),(0,-1)}
    for (a,b),(x,y) in it.permutations(set(P),2):
        u,v=y-b,a-x;g=math.gcd(u,v);rays.add((u//g,v//g))
    rays=sorted(rays,key=lambda v:math.atan2(v[1],v[0]));yield (0,0)
    for (a,b),(x,y) in zip(rays,rays[1:]+rays[:1]):
        assert a*y>b*x
        yield (a,b);yield (a+x,b+y)
def catalog(V):
    orders={tuple(levels(v)) for v in V}
    exact={tuple(next(laws(C,k)) for k in ks) for C in orders}
    merged=[{q for C in orders for q in laws(C,k,True)} for k in ks]
    checks=[0]*len(ks)
    for v in V:
        # Integer scores: put the two cell edges half an integer beyond
        # the desired extreme levels. Verify all direction-block incidences.
        groups=sorted(set(v),reverse=True);C=levels(v)
        for i,k in enumerate(ks):
            cut=next(j for j in range(len(groups)) if len(C[j+1])>=k)
            for a in range(cut+1):
                for b in range(cut,len(groups)):
                    L=2*groups[b]-1;U=2*groups[a]+1
                    assert {j for j,x in enumerate(v) if 2*x>U}==C[a]
                    assert {j for j,x in enumerate(v) if 2*x>L}==C[b+1]
                    checks[i]+=1
    return exact,merged,checks

ft=defaultdict(list)
for r in read('features.csv'):ft[group(r)].append(r)
rows=read('dates.csv');names=[p for p in rows[0] if p.startswith('mls_')]
X={(group(r),r['model'],r['date']):[F(r[p]) for p in names] for r in rows}
days=sorted({t for b,m,t in X});assert len(days)==15 and len(names)==13
actions=defaultdict(dict)
for r in read('actions.csv'):
    b,m,k,p=key(r);t=r['date'];q=unpack(r)
    v=X[b,m,t] if m!='upper' else [F(h['top']) for h in ft[b]]
    assert rank(quant(v,p),k)==q
    actions[key(r)][t]=q
def Q(b,m,k,t):return actions[b,m,k,'8'][t]
out=[];exceptions={};maxerr=0
for b,f in ft.items():
    col=lambda c:[F(r[c]) for r in f]
    h=col('unsplit');P=list(zip(quant(col('top')),quant(col('bottom'))))
    assert [a+c for a,c in P]==quant(h)
    one,O,ci=catalog([[s*x for x in quant(h)] for s in (-1,0,1)])
    two,L,cj=catalog([[x*u+y*v for x,y in P] for u,v in directions(P)])
    assert one<=two and all(a<=c for a,c in zip(O,L))
    fits={m:[tuple(Q(b,m,k,t) for k in ks) for t in days] for m in models}
    slopes=[]
    for t in days:
        x=X[b,'K',t];s=(x[4]-x[12])/(h[4]-h[12]);a=x[12]-s*h[12];slopes.append(s)
        fit=[a+s*u for u in h];maxerr=max(maxerr,max(abs(v-u) for v,u in zip(x,fit)))
        assert quant(fit)==quant(x)
        v=quant([a+s*u/10**8 for u in quant(h)])
        assert all(rank(v,k)==Q(b,'K',k,t) for k in ks)
    assert all(q in two for m in ('B','Z','ZK','upper') for q in fits[m])
    bad=[t for t,q in zip(days,fits['K']) if q not in two]
    if bad:exceptions[str(b)]=bad
    for i,k in enumerate(ks):
        F1={q[i] for q in one};F2={q[i] for q in two}
        assert all(q[i] in (O[i] if m in ('B','K') else L[i]) for m in models for q in fits[m])
        assert sum(q[i] not in F1 for q in fits['K'])==sum(q[i] not in F2 for q in fits['K'])==len(bad)
        out.append(dict(width=b[0],readout=b[1],k=k,one=len(F1),two=len(F2),joint_two=len(two),
            merged_one=len(O[i]),merged_two=len(L[i]),trials_one=ci[i],trials_two=cj[i],
            K_distinct=len({q[i] for q in fits['K']}),
            K_negative=sum(s<0 for s in slopes),K_outside_both=len(bad),
            Z_actions_equal=sum(x[i]==z[i] for x,z in zip(fits['upper'],fits['Z']))))
assert exceptions=={str((2,'block')):[f'2002-07-{j}' for j in (17,18,19,20,22,23)]}
K=actions[(2,'block'),'K',2,'8'];assert Counter(len(q[1]) for q in K.values())=={4:8,5:6,2:1}
assert maxerr<F(1,10**15)
trials=sum(r['trials_one']+r['trials_two'] for r in out)

# Check only the archived outcome summaries: no raw water table is needed.
daily=defaultdict(dict);score={key(r):r for r in read('scores.csv')}
for r in read('daily.csv'):daily[key(r)][r['date']]=r
for key0,r in score.items():
    b,m,k,p=key0;acts=actions[key0];freq=Counter(acts.values())
    assert len(acts)==15 and len(freq)==int(r['distinct']) and max(freq.values())==int(r['most_days'])
    assert sum(q!=Q(b,m,k,t) for t,q in acts.items())==int(r['change_from_8'])
    if p!='8':continue
    a=daily[key0];assert sorted(a)==days
    for t in days:assert a[t]['upper']==daily[b,'upper',k,p][t]['regret']
    for src,dst in [('regret','regret'),('first','repeat_first')]:
        assert abs(sum(float(x[src]) for x in a.values())/15-float(r[dst]))<1e-9
    diff=[float(x['regret'])-float(x['upper']) for x in a.values()]
    assert [sum(d< -1e-8 for d in diff),sum(abs(d)<1e-8 for d in diff),sum(d>1e-8 for d in diff)]==[int(r[j+'_upper']) for j in ('better_than','tied_with','worse_than')]
def gain(b,k,t,template=None):
    return F(daily[b,'Z',k,'8'][t]['regret'])-F(daily[template or b,'upper',k,'8'][t]['regret'])
improved=Counter();cross=Counter()
for r in out:
    b=group(r);k=r['k'];d=[gain(b,k,t) for t in days]
    same=lambda t:Q(b,'Z',k,t)==Q(b,'upper',k,t)
    assert min(d)>=0 and all(not same(t) or x==0 for t,x in zip(days,d))
    r.update(Z_utility_equal=d.count(0),upper_better=sum(v>0 for v in d),
        upper_worse=sum(v<0 for v in d),four_m_port_law_worse=sum(gain(b,k,t,(4,'block'))<0 for t in days))
    for t,v in zip(days,d):
        if v:improved[str(date.fromisoformat(t)+timedelta(days=1))]+=1
        cross[str(k)]+=gain(b,k,t,(4,'block'))<0
counter=[dict(width=b[0],readout=b[1],precision=p,Z_better=int(r['better_than_upper']))
         for (b,m,k,p),r in score.items() if m=='Z' and k==2 and int(r['better_than_upper'])]
assert len(counter)==2 and all(r['precision']=='4' and r['Z_better']==2 for r in counter)
for fn in ('lock.json','checks.json'):
    if (R/fn).is_file():
        d=json.loads((R/fn).read_bytes())
        for name,sha in d.get('files',d.get('generated',{})).items():
            if name in hashes:assert hashes[name]==sha
tot={c:sum(r[c] for r in out) for c in ('Z_actions_equal','Z_utility_equal','upper_better','upper_worse')}
assert list(tot.values())==[202,251,19,0]
summary=dict(actions_checked=sum(map(len,actions.values())),scores_checked=len(score),daily_checked=sum(map(len,daily.values())),
    K_affine_max_error=float(maxerr),K_outside_direction_by_decision=exceptions,totals=tot,witness_trials=trials,
    upper_gain_by_target=improved,losses_using_same_4m_law=cross,Z_two_port_exceptions_in_scores=counter,sha256=hashes)
save('audit.csv',out);(H/'checks.json').write_bytes((json.dumps(summary,indent=2)+'\n').encode())
print(summary['actions_checked'],'actions;',summary['daily_checked'],'daily entries;',tot)
