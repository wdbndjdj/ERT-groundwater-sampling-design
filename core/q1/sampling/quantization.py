"""Finite catalogues for exact projections and uniform rounding after an affine fit.
Use integer constructions throughout; scores are only used for membership, never optimisation.
"""
from pathlib import Path
from itertools import combinations,product
from math import gcd
from functools import cmp_to_key
from decimal import Decimal,ROUND_HALF_EVEN
from hashlib import sha256
from fractions import Fraction
import csv,json
HERE=Path(__file__).resolve().parent
SRC=HERE/'resolution';OUT=HERE/'quantization';P=HERE.parent/'protocols'
def get(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rows):
    OUT.mkdir(parents=True,exist_ok=True)
    with (OUT/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def digest(path):return sha256(path.read_bytes()).hexdigest()
def code(obj):return json.dumps(obj,separators=(',',':'))
def unit(x):return int((Decimal(x)*10**8).to_integral_value(rounding=ROUND_HALF_EVEN))
def primitive(a,b):
    d=gcd(a,b);assert d>0
    return a//d,b//d
def half(v):return int(v[1]<0 or (v[1]==0 and v[0]<0))
def cross(u,v):return u[0]*v[1]-v[0]*u[1]
def compare(u,v):
    if half(u)!=half(v):return half(u)-half(v)
    h=cross(u,v)
    return (h<0)-(h>0)
def directions(feat):
    if len(feat[0])==1:return [(1,),(-1,),(0,)]
    rays=set()
    for (x,y),(u,v) in combinations(feat,2):
        if (x,y)!=(u,v):
            rays.update((primitive(y-v,u-x),primitive(v-y,x-u)))
    rr=sorted(rays,key=cmp_to_key(compare))
    assert len(rr)>2
    inside=[]
    for a,b in zip(rr,rr[1:]+rr[:1]):
        assert cross(a,b)>0
        inside.append(primitive(a[0]+b[0],a[1]+b[1]))
    return rr+inside+[(0,0)]
def policy(score,k):
    threshold=sorted(score,reverse=True)[k-1]
    return completion(score,k,threshold,threshold)
def completion(score,k,low,high):
    keep=tuple(i for i,v in enumerate(score) if v>high)
    pool=tuple(i for i,v in enumerate(score) if low<=v<=high)
    assert len(keep)<k<=len(keep)+len(pool)
    return tuple(sorted(tuple(sorted(keep+ext)) for ext in combinations(pool,k-len(keep))))
def catalogue(feat,dirs,k):
    exact={};expanded={};count=0
    for v in dirs:
        s=[sum(a*b for a,b in zip(x,v,strict=True)) for x in feat]
        tiers=sorted(set(s),reverse=True)
        pivot=tiers.index(sorted(s,reverse=True)[k-1])
        for high,low in product(tiers[:pivot+1],tiers[pivot:]):
            action=completion(s,k,low,high)
            # Unrounded scores s are integers. A bin centred on the midpoint,
            # with width (high-low+1), puts every wanted tier strictly inside
            # and excludes both neighbours. No midpoint convention is needed.
            den=high-low+1
            rebuilt=policy([round(Fraction(2*y-high-low,2*den)) for y in s],k)
            assert action==rebuilt
            witness=(v,low,high)
            if low==high:exact.setdefault(action,witness)
            expanded.setdefault(action,witness);count+=1
    assert set(exact)<=set(expanded)
    return exact,expanded,count
def families():
    rec=digest(P/'12_quantization.md')
    assert rec==(P/'12.sha256').read_text().split()[0]
    seal=json.loads((SRC/'lock.json').read_bytes());checks=json.loads((SRC/'checks.json').read_bytes())
    assert digest(SRC/'features.csv')==seal['files']['features.csv']
    assert digest(SRC/'actions.csv')==checks['generated']['actions.csv']
    feats=get(SRC/'features.csv');choices=[r for r in get(SRC/'actions.csv') if r['precision']=='8']
    stats=[];archive=[];labels=[];total=0
    for w,mode,rank in product(('4','2','1'),('block','point'),('one','two')):
        def ok(r):return r['width']==w and r['readout']==mode
        names=('unsplit',) if rank=='one' else ('top','bottom')
        a=[tuple(unit(r[u]) for u in names) for r in feats if ok(r)]
        assert len(a)==13
        dirs=directions(a)
        for k in (1,2,4):
            meta=dict(width=w,readout=mode,rank=rank,k=k)
            E,A,n=catalogue(a,dirs,k);total+=n
            ids={f:i+1 for i,f in enumerate(sorted(A))}
            for f,tag in ids.items():
                v,low,high=E.get(f,A[f])
                archive.append(dict(**meta,id=tag,exact=int(f in E),n=len(f),sets=code(f),
                    direction=code(v),low=low,high=high))
            selected=[r for r in choices if ok(r) and int(r['k'])==k and
                r['model'] in (('B','K') if rank=='one' else ('Z','ZK'))]
            assert len(selected)==30
            miss=missing=0
            for r in selected:
                action=tuple(tuple(t) for t in json.loads(r['sets']))
                miss+=int(action not in E);missing+=int(action not in A)
                labels.append(dict(**meta,model=r['model'],date=r['date'],exact=int(action in E),id=ids.get(action,0)))
            stats.append(dict(**meta,ndirections=len(dirs),nexact=len(E),nexpanded=len(A),checked=n,
                              decisions=len(selected),outside_exact=miss,outside_expanded=missing))
    write('catalogue.csv',archive);write('membership.csv',labels);write('counts.csv',stats)
    info=dict(protocol=rec,code=digest(Path(__file__)),n_witness=total,n_entries=len(archive),n_checks=len(labels),
              outside_exact=sum(r['outside_exact'] for r in stats),outside_expanded=sum(r['outside_expanded'] for r in stats),
              files={k:digest(OUT/k) for k in ['catalogue.csv','membership.csv','counts.csv']})
    (OUT/'certified.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    print(info,flush=True)
def water_summary():
    from score import load,water,dt,np
    seal=json.loads((OUT/'certified.json').read_bytes())
    assert seal['code']==digest(Path(__file__)) and all(digest(OUT/f)==h for f,h in seal['files'].items())
    _,ports,_,_=load()
    series=water(ports)
    bg=np.nanmedian(np.vstack([v for d,v in series.items() if dt.date(2002,7,11)<=d<=dt.date(2002,7,15)]),axis=0)
    lab=get(OUT/'membership.csv');lib=get(OUT/'catalogue.csv');rows=[]
    times=sorted(set(r['date'] for r in lab))
    Y=np.vstack([np.maximum(0,np.nanmedian(series[dt.date.fromisoformat(t)+dt.timedelta(days=1)],axis=0)-bg) for t in times])
    assert Y.shape==(15,13) and np.isfinite(Y).all()
    for r in get(OUT/'counts.csv'):
        meta={k:r[k] for k in ('width','readout','rank','k')}
        def member(z):return all(z[k]==v for k,v in meta.items())
        candidates=[z for z in lib if member(z)]
        for cls in ('exact','expanded'):
            sub=[z for z in candidates if cls=='expanded' or z['exact']=='1']
            regrets={}
            for z in sub:
                indexes=np.array(json.loads(z['sets']))
                regrets[z['id']]=Y.max(1)-Y[:,indexes].max(2).mean(1)
            v=np.array(list(regrets.values()))
            rows.append(dict(**meta,kind=cls,count=len(sub),lower=v.min(0).mean(),fixed=v.mean(1).min(),
                not_represented=sum(z['id'] not in regrets for z in lab if member(z))))
    write('envelopes.csv',rows)
    print('Primary two-depth catalogues:')
    for r in rows:
        if r['k']=='2' and r['width']=='4' and r['readout']=='block':print(r)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    families();water_summary()
