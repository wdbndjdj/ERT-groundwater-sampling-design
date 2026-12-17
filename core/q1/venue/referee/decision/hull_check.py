"""Independent, exact k-sum polygon cross-check; does not use the angular code.

Reads only the already archived, non-water electrical features, actions, hashes,
and catalogue. Does not import the project code, fit models, or use any outcome.
Run: python -B -X utf8 work/q1/venue/referee/decision/hull_check.py
"""
from pathlib import Path
from decimal import Decimal, ROUND_HALF_EVEN
from itertools import combinations
from collections import defaultdict,Counter
from hashlib import sha256
from math import comb
import csv,json
HERE=Path(__file__).resolve().parent
DEPTH=HERE.parents[2]/'sampling'/'depth'
def read(name):
    with (DEPTH/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def digest(p):return sha256(p.read_bytes()).hexdigest()
def units(a):return int((Decimal(a)*10**8).to_integral_value(rounding=ROUND_HALF_EVEN))
def sets(s):return frozenset(tuple(v) for v in json.loads(s))
def orient(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def chain(seq):
    out=[]
    for x in seq:
        while len(out)>=2 and orient(out[-2],out[-1],x)<=0:out.pop()
        out.append(x)
    return out
def hull(points):
    a=sorted(set(points));lo=chain(a);hi=chain(a[::-1]);p=lo[:-1]+hi[:-1]
    assert len(p)>=3 and all(orient(p[i-2],p[i-1],p[i])>0 for i in range(len(p)))
    return p
lock=json.loads((DEPTH/'lock.json').read_text())
for fname,ref in lock['files'].items():assert digest(DEPTH/fname)==ref,fname
a=read('features.csv');f=[(units(r['z1']),units(r['z2'])) for r in a]
z=[units(r['unsplit']) for r in a]
c=read('catalogue.csv');observed=read('actions.csv')
report={'inputs':{p:lock['files'][p] for p in ('features.csv','catalogue.csv','actions.csv')},
        'ports':len(a),'distinct_layer_features':len(set(f)),
        'ranker':'Separate split features rounded to 8 decimal places. Integer subset sums; no floating direction search.',
        'comparison':'Uniform distributions identified by their full support of labelled subsets, retaining distinct coincident scores.',
        'budgets':{}}
for k in (1,2,4):
    # Linear scores expose vertices, edges, or (at zero) the entire polygon.
    d=defaultdict(set);one=defaultdict(set)
    for S in combinations(range(len(a)),k):
        d[tuple(sum(f[i][j] for i in S) for j in (0,1))].add(S)
        one[sum(z[i] for i in S)].add(S)
    P=hull(d);V=[frozenset(d[v]) for v in P];E=[]
    for u,v in zip(P,P[1:]+P[:1]):
        assert all(orient(u,v,x)>=0 for x in d)
        E.append(frozenset(t for x,indices in d.items() if orient(u,v,x)==0 for t in indices))
    allsets=frozenset(t for subsets in d.values() for t in subsets)
    assert len(allsets)==comb(len(a),k)
    face_rules=set(V+E+[allsets])
    by_id={int(r['policy']):sets(r['sets']) for r in c if int(r['k'])==k}
    unsplit={frozenset(one[min(one)]),frozenset(one[max(one)]),allsets}
    assert face_rules==set(by_id.values()) and len(face_rules)==len(by_id)
    assert unsplit=={sets(r['sets']) for r in c if int(r['k'])==k and int(r['also_unsplit'])}
    assert unsplit<=face_rules
    obs=[r for r in observed if int(r['k'])==k]
    for r in obs:
        policy=sets(r['sets'])
        assert policy==by_id[int(r['policy'])]
        assert r['model'] not in ('B','K') or policy in unsplit
    pos={q:'vertex' if q in V else 'edge' if q in E else 'whole' for q in face_rules}
    usage={m:dict(Counter(pos[sets(r['sets'])] for r in obs if r['model']==m)) for m in ('B','K','Z','ZK')}
    # Nonzero coefficients give proper exposed faces only. This is not the support of the all-tie random draw.
    covered=set().union(*V,*E)
    report['budgets'][k]=dict(labelled_subsets=len(allsets),unique_sums=len(d),vertices=len(V),edges=len(E),
          zero_vector_whole_polygon=1,unsplit_rules=len(unsplit),split_rules=len(face_rules),
          unique_deterministic_rules=sum(len(x)==1 for x in face_rules),
          subsets_appearing_with_nonzero_direction=len(covered),all_directions_support=len(allsets),
          exact_match_to_angular_catalogue=True,observed_rules_matched=len(obs),observed_face_types=usage,
          vertex_rule_support_sizes=sorted(map(len,V)),edge_rule_support_sizes=sorted(map(len,E)))
report['all_180_actions_verified']=len(observed)==180
out=json.dumps(report,indent=2)
(HERE/'hull_check.json').write_text(out+'\n',encoding='utf-8')
print(out)
