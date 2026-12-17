"""A geometry-only construction and two independent proofs of completeness.
No imported data, electrical code or water results. Python standard library.
"""
from collections import defaultdict,Counter
from functools import cmp_to_key,lru_cache
from hashlib import sha256
from itertools import combinations
from math import comb,gcd,fsum,erfc,sqrt,exp,pi
from pathlib import Path
from random import Random
import json,csv

P=Path(__file__).resolve().parent
PROTOCOL=P.parents[2]/'protocols'/'09_depth.md'
SD=0.45;SCALE=10**8
DEPTH=(726,909,1085,1277,1461,1643,1828,2012,2194,2378,2561,2746,2923) # cm
LAYER=tuple((d-600)//400 for d in DEPTH)
BUDGET=(1,2,4)
def digest(f):return sha256(f.read_bytes()).hexdigest()
def commit():
    f=[P/'PLAN.md',PROTOCOL]
    assert (P/'PLAN.sha256').read_text().splitlines()==[f'{digest(a)}  {a.name}' for a in f]
def save(name,rows):
    with (P/name).open('w',encoding='utf8',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def json_write(name,obj):
    (P/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def integrate(f,a,b,tol=2e-14):
    def approx(a,b):return (b-a)*(f(a)+4*f((a+b)/2)+f(b))/6
    def rec(a,b,h,eps,depth):
        c=(a+b)/2;l=approx(a,c);r=approx(c,b)
        diff=l+r-h
        if abs(diff)<15*eps:return l+r+diff/15
        assert depth
        return rec(a,c,l,eps/2,depth-1)+rec(c,b,r,eps/2,depth-1)
    return rec(a,b,approx(a,b),tol,28)
def fraction(a,b,d,u):
    def cdf(x):return .5*erfc(-x/(SD*sqrt(2)))
    def fn(s):
        if s>(d+u)/2:return cdf(u-s)-cdf(d-s)
        return cdf(s-d)-cdf(s-u)
    def missing(s):return cdf(d-s)+cdf(s-u)
    def anti(x):return x*cdf(x)+SD/sqrt(2*pi)*exp(-x*x/(2*SD*SD))
    brute=integrate(fn,a,b)/(b-a)
    loss=integrate(missing,a,b)/(b-a)
    # Pick a tail-stable representation; the deepest cell and the missed
    # area in an almost full cell should not be obtained as 1 minus 1.
    analytic=fsum((anti(u-a),-anti(u-b),-anti(d-a),anti(d-b)))/(b-a)
    deficit=fsum((anti(d-a),-anti(d-b),anti(b-u),-anti(a-u)))/(b-a)
    if deficit<.5:analytic=1-deficit
    assert max(abs(brute-analytic),abs(loss-deficit),abs(brute+loss-1))<2e-12
    x=round(brute*SCALE)
    assert x==round(analytic*SCALE) and .5-abs(brute*SCALE-x)>2e-5
    return analytic,deficit,brute,x
def make_features():
    out=[];zs=[]
    for layer,a in enumerate(range(6,30,4)):
        b=a+4
        row=dict(layer=layer,start_m=a,end_m=b,ports=';'.join(str(j+1) for j,l in enumerate(LAYER) if l==layer))
        for n,(d,u) in [('upper',(7,14.6)),('lower',(14.6,22.2)),('whole',(7,22.2))]:
            val,miss,check,integer=fraction(a,b,d,u)
            row[n]=val;row[n+'_deficit']=miss;row[n+'_quadrature']=check;row[n+'_integer']=integer
        row['integral_gap']=row['upper']+row['lower']-row['whole']
        row['integer_gap']=row['upper_integer']+row['lower_integer']-row['whole_integer']
        assert abs(row['integral_gap'])<2e-14
        # Convolution with a centered Gaussian and equal-width cell
        # averaging preserve strict ordering by distance from the midpoint.
        row['exact_priority']=-abs((a+b)*50-1460)
        out.append(row)
    exact=sorted(range(6),key=lambda i:out[i]['exact_priority'])
    assert exact==sorted(range(6),key=lambda i:out[i]['whole']) and len(set(r['exact_priority'] for r in out))==6
    assert out[1]['whole_integer']==out[2]['whole_integer'] and out[1]['whole_deficit']>out[2]['whole_deficit']
    split=tuple((r['upper_integer'],r['lower_integer']) for r in out)
    assert len(set(split))==6
    return out,split
def primitive(u,v):
    g=gcd(u,v)
    return (u//g,v//g) if g else (0,0)
def det(u,v):return u[0]*v[1]-u[1]*v[0]
def sub(u,v):return (u[0]-v[0],u[1]-v[1])
def angle(u,v):
    def flag(w):return int(w[1]<0 or (w[1]==0 and w[0]<0))
    if flag(u)!=flag(v):return flag(u)-flag(v)
    return -det(u,v)
def vectors(split):
    lines=set()
    for a,b in combinations(split,2):
        x,y=sub(a,b);r=primitive(y,-x)
        lines.add(r);lines.add((-r[0],-r[1]))
    rays=sorted(lines,key=cmp_to_key(angle))
    yield 'origin',(0,0),[]
    for i,r in enumerate(rays):
        t=rays[(i+1)%len(rays)]
        assert det(r,t)>0
        yield 'ray',r,[]
        points=[primitive(r[0]*a+t[0]*b,r[1]*a+t[1]*b) for a,b in [(1,1),(2,1),(1,2)]]
        assert all(det(r,d)>0 and det(d,t)>0 for d in points)
        yield 'sector',points[0],points[1:]
def dot(f,d):return f[0]*d[0]+f[1]*d[1]
def pattern(values):
    unique=sorted(set(values),reverse=True)
    return tuple(unique.index(v)+1 for v in values)
def completion(feature,k):
    v=tuple(feature[j] for j in LAYER);cut=sorted(v,reverse=True)[k-1]
    sure=tuple(j+1 for j,x in enumerate(v) if x>cut);tied=tuple(j+1 for j,x in enumerate(v) if x==cut)
    return tuple(sorted(tuple(sorted(sure+t)) for t in combinations(tied,k-len(sure))))
def family_id(family):
    key=json.dumps(family,separators=(',',':')).encode('ascii')
    return f'{len(family[0])}p_'+sha256(key).hexdigest()[:16]
def boundary(points):
    def half(pts):
        h=[]
        for q in pts:
            while len(h)>1 and det(sub(h[-1],h[-2]),sub(q,h[-1]))<=0:h.pop()
            h.append(q)
        return h
    p=sorted(set(points))
    hull=half(p)[:-1]+half(reversed(p))[:-1]
    assert len(hull)>=3
    return hull
def exposed_families(split,k):
    # For fixed k, choosing the k largest individual scores is identical
    # to maximizing the linear score of the vector sum of a k-subset.
    buckets=defaultdict(list)
    for q in combinations(range(1,14),k):
        s=tuple(sum(split[LAYER[i-1]][j] for i in q) for j in range(2))
        buckets[s].append(q)
    hull=boundary(buckets)
    options={tuple(combinations(range(1,14),k))}
    for i,x in enumerate(hull):
        y=hull[(i+1)%len(hull)];p=sub(y,x)
        options.add(tuple(buckets[x]))
        signs={z:det(p,sub(z,x)) for z in buckets}
        assert min(signs.values())==0
        tied=tuple(sorted(q for z in buckets if signs[z]==0 for q in buckets[z]))
        options.add(tied)
    assert len(options)==2*len(hull)+1
    return options,hull,len(buckets)
def run():
    commit();rows,split=make_features()
    save('features.csv',rows)
    rules={k:{'single':set(),'exact':set(),'split':set()} for k in BUDGET}
    registry={};membership=defaultdict(set)
    def add(k,scope,vals,tag):
        fam=completion(vals,k);key=family_id(fam)
        assert registry.setdefault(key,fam)==fam
        rules[k][scope].add(key);membership[key].add(tag)
        return key
    rays=list(vectors(split));details=[];all_patterns=set()
    for i,(tag,d,others) in enumerate(rays):
        vals=tuple(dot(z,d) for z in split)
        ranks=pattern(vals);all_patterns.add(ranks)
        if tag=='sector':assert len(set(ranks))==6
        elif tag=='ray':assert 1<len(set(ranks))<6
        else:assert len(set(ranks))==1
        for j in others:assert pattern(tuple(dot(z,j) for z in split))==ranks
        rec=dict(index=i,kind=tag,a=d[0],b=d[1],ranks=' '.join(map(str,ranks)))
        for k in BUDGET:rec['action_'+str(k)]=add(k,'split',vals,tag)
        details.append(rec)
    assert len(all_patterns)==len(rays)
    for scope,source in [('single','whole_integer'),('exact','exact_priority')]:
        for sign in (-1,0,1):
            vals=tuple(sign*r[source] for r in rows)
            rec=dict(index=len(details),kind=scope,a=sign,b='',ranks=' '.join(map(str,pattern(vals))))
            for k in BUDGET:rec['action_'+str(k)]=add(k,scope,vals,scope+str(sign))
            details.append(rec)
    save('directions.csv',details)
    rng=Random(9241341);n=4096
    for _ in range(n):
        d=(rng.randint(-10**12,10**12),rng.randint(-10**12,10**12))
        vals=tuple(dot(z,d) for z in split)
        assert pattern(vals) in all_patterns
        for k in BUDGET:assert family_id(completion(vals,k)) in rules[k]['split']
    audit={};contour=[]
    for k,maps in rules.items():
        expected,hull,n_sums=exposed_families(split,k)
        assert {registry[q] for q in maps['split']}==expected
        assert len(maps['single'])==len(maps['exact'])==3
        audit[k]=dict(subsets=comb(13,k),subset_sums=n_sums,vertices=len(hull),split=len(expected),
                      single_in_split=maps['single']<=maps['split'],exact_in_split=maps['exact']<=maps['split'],
                      single_only=sorted(maps['single']-maps['split']),exact_only=sorted(maps['exact']-maps['split']),
                      singleton_distributions=sum(len(q)==1 for q in expected),
                      reachable_subsets_nonzero=len(set(q for f in expected if len(f)<comb(13,k) for q in f)))
        for i,x in enumerate(hull):contour.append(dict(k=k,index=i,x=x[0],y=x[1]))
    save('hulls.csv',contour)
    desc=[]
    for key,f in sorted(registry.items()):
        k=len(f[0])
        desc.append(dict(k=k,id=key,actions=len(f),in_single=key in rules[k]['single'],
                         in_exact=key in rules[k]['exact'],in_split=key in rules[k]['split'],
                         occurrence=';'.join(sorted(membership[key])),ports=';'.join('+'.join(map(str,q)) for q in f)))
    save('action_sets.csv',desc)
    payload=dict(depth_cm=DEPTH,layers=LAYER,classes={k:{j:sorted(v) for j,v in m.items()} for k,m in rules.items()},families=registry)
    json_write('frozen_actions.json',payload)
    report=dict(summary=audit,rays=sum(kind=='ray' for kind,d,w in rays),sectors=sum(kind=='sector' for kind,d,w in rays),
                zero=1,independent_directions=n,all_hulls_equal=True,integer_gaps=[r['integer_gap'] for r in rows],
                max_integral_gap=max(abs(r['integral_gap']) for r in rows),
                files={n:digest(P/n) for n in ['PLAN.md','PLAN.sha256','geometry.py','features.csv','directions.csv',
                                               'hulls.csv','action_sets.csv','frozen_actions.json']})
    json_write('geometry_lock.json',report)
    print(json.dumps(report,indent=2));print('Lock SHA256:',digest(P/'geometry_lock.json'))
if __name__=='__main__':run()
