"""Independently match record 12's labelled catalogues, witnesses and water bounds."""
from prefix import H,Q,R,F,rows,save,build,sets,pair,U,json,hashlib,math,defaultdict
from datetime import date,timedelta
from statistics import median
from functools import lru_cache

if not __debug__:raise RuntimeError('Run without -O.')
B=Q/'sampling/quantization';water=Q/'external_na/derived/water.csv'
def code(r):return int(r['width']),r['readout'],int(r['k']),r['rank']
def family(r):return tuple(sorted(tuple(sorted(q)) for q in json.loads(r['sets'])))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
auth=json.loads((B/'certified.json').read_text(encoding='utf8'))
for p,s in auth['files'].items():assert sha(B/p)==s
assert sha(Q/'protocols/12_quantization.md')==auth['protocol']
info,lib=build()
features=defaultdict(list)
for r in rows(R/'features.csv'):features[int(r['width']),r['readout']].append(r)
ids={};roster=defaultdict(set);nm=0
for r in rows(B/'catalogue.csv'):
    c=code(r);w,m,k,g=c;E,L=lib[c]
    S=family(r);q=pair([frozenset(x) for x in S])
    assert len(S)==int(r['n']) and S==sets(q,k) and q in L and (q in E)==bool(int(r['exact']))
    assert q not in roster[c];roster[c].add(q);ids[c,int(r['id'])]=q
    # Independently transform every actual interval into the zero cell,
    # with a quarter integer of slack at its edges, then reconstruct the law.
    cols=('unsplit',) if g=='one' else ('top','bottom');v=json.loads(r['direction'])
    p=[sum(round(F(f[t])*10**8)*a for t,a in zip(cols,v)) for f in features[w,m]]
    a,b=int(r['low']),int(r['high']);assert a in p and b in p and a<=b
    z=[round(F(4*x-2*(a+b),4*(b-a)+2)) for x in p]
    I=frozenset(i for i in U if z[i]>0);J=frozenset(i for i in U if z[i]>=0)
    assert len(I)<k<=len(J) and (J if len(J)==k else I,J)==q
    nm+=len(S)
assert set(roster)==set(lib) and all(roster[c]==lib[c][1] for c in lib)
actions={(int(r['width']),r['readout'],int(r['k']),r['model'],r['date']):family(r)
         for r in rows(R/'actions.csv') if r['precision']=='8' and r['model']!='upper'}
outside=defaultdict(int);seen=set()
for r in rows(B/'membership.csv'):
    c=code(r);key=c[:3]+(r['model'],r['date']);q=ids[c,int(r['id'])]
    assert key not in seen and actions[key]==sets(q,c[2])
    assert (q in lib[c][0])==bool(int(r['exact']))
    outside[c]+=int(q not in lib[c][0]);seen.add(key)
assert seen==set(actions)
checks={code(r):r for r in rows(B/'counts.csv')}
assert sum(int(r['checked']) for r in checks.values())==auth['n_witness']
for r in rows(H/'audit.csv'):
    for label in ('one','two'):
        assert checks[int(r['width']),r['readout'],int(r['k']),label]['checked']==r['trials_'+label]
for r in rows(B/'counts.csv'):
    c=code(r);e,l=lib[c]
    assert [int(r[a]) for a in ('nexact','nexpanded','outside_exact','outside_expanded')]==[len(e),len(l),outside[c],0]

# No profile is opened until after all fixed-law checks.
assert sha(water)==json.loads((Q/'sampling/water_score/checks.json').read_bytes())['water']
names=[j for j in rows(R/'dates.csv')[0] if j.startswith('mls_')]
profiles=defaultdict(list)
for r in rows(water):profiles[r['nominal_datetime'][:10]].append(r)
def med(a):return tuple(median([F(r[p]) for r in a if r[p]]) for p in names)
ref=med([r for t,rr in profiles.items() if '2002-07-11'<=t<='2002-07-15' for r in rr])
Y=[];days=sorted({k[-1] for k in actions})
for d in days:
    t=str(date.fromisoformat(d)+timedelta(days=1))
    Y.append(tuple(max(F(0),x-z) for x,z in zip(med(profiles[t]),ref)))
assert len(Y)==15
@lru_cache(None)
def scores(k,q):
    M,B=q;T=B-M;r=k-len(M);ans=[]
    for y in Y:
        base=max((y[i] for i in M),default=F(0))
        val=base
        if r:
            z=sorted(y[i] for i in T)
            val=sum(math.comb(j,r-1)*max(base,z[j]) for j in range(r-1,len(z)))/math.comb(len(T),r)
        ans.append(max(y)-val)
    return tuple(ans)
delta=[];bounds=[]
for a in rows(B/'envelopes.csv'):
    c=code(a);i={'exact':0,'expanded':1}[a['kind']];bank=lib[c][i]
    assert int(a['count'])==len(bank) and int(a['not_represented'])==(0 if i else outside[c])
    Y0=[scores(c[2],q) for q in bank]
    floor=sum(map(min,zip(*Y0)))/15;fixed=min(map(sum,Y0))/15
    delta.extend((abs(float(floor)-float(a['lower'])),abs(float(fixed)-float(a['fixed']))))
    bounds.append(dict(width=c[0],readout=c[1],k=c[2],family=c[3],kind=a['kind'],lower=str(floor),fixed=str(fixed)))
assert len(bounds)==2*len(lib)==72 and max(delta)<1.e-10
save(H/'bounds.csv',bounds)

# Recheck the independent support controls, including the archived
# non-reference precision cases, with the same order-statistic identity.
P=defaultdict(dict)
def cell(r):return int(r['width']),r['readout'],int(r['k']),r['model'],r['precision']
for r in rows(R/'actions.csv'):P[cell(r)][r['date']]=pair([frozenset(q) for q in family(r)])
V={c:[scores(c[2],a[t])[i] for i,t in enumerate(days)] for c,a in P.items()}
control=[];counter=[];clipped=0
for r in rows(R/'scores.csv'):
    c=cell(r);w,m,k,model,prec=c
    v=V[c];u=V[w,m,k,'upper',prec];ref=V[w,m,k,'K',prec];first=scores(k,P[c][days[0]])
    for col,x in [('regret',sum(v)),('repeat_first',sum(first)),('K_minus_model',sum(ref)-sum(v)),
                  ('upper_minus_model',sum(u)-sum(v))]:control.append(abs(float(x/15)-float(r[col])))
    assert [int(r[a+'_upper']) for a in ('better_than','tied_with','worse_than')]==[
        sum(x<y for x,y in zip(v,u)),sum(x==y for x,y in zip(v,u)),sum(x>y for x,y in zip(v,u))]
    if model!='Z':continue
    for i,t in enumerate(days):
        if v[i]<u[i]:counter.append([w,m,k,prec,str(date.fromisoformat(t)+timedelta(days=1))])
        if prec=='8' and k<4 and P[c][t]!=P[w,m,k,'upper',prec][t]:
            assert v[i]==u[i]==max(Y[i]);clipped+=1
assert max(control)<1.e-9 and clipped==34
report=dict(policies=len(ids),labelled_sets=nm,membership=len(seen),outside_exact=sum(outside.values()),
    outside_expanded=0,scalar_bounds_checked=len(delta),max_absolute_discrepancy=max(delta),
    witness_trials=auth['n_witness'],support_score_fields_checked=len(control),support_max_error=max(control),
    Z_above_upper=counter,Z_differs_zero_utility_k1_k2=clipped,
    sha256={p.relative_to(Q).as_posix():sha(p) for p in [R/'dates.csv',R/'actions.csv',R/'features.csv',
      R/'scores.csv',B/'certified.json',B/'catalogue.csv',B/'counts.csv',B/'membership.csv',B/'envelopes.csv',
      Q/'protocols/12_quantization.md',Q/'sampling/water_score/checks.json',water]})
(H/'comparison.json').write_bytes((json.dumps(report,indent=2)+'\n').encode())
print({k:v for k,v in report.items() if k!='sha256'})
