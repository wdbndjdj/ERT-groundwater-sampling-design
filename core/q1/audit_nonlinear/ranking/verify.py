"""Standard-library readback of synthetic layer decisions, not a forward or fit rerun."""
from collections import Counter
import argparse
import csv
import hashlib
from itertools import product,combinations
import json
import math as m
from pathlib import Path
from statistics import fmean

HERE=Path(__file__).resolve().parent
XS=(2.,4.5,7.,9.5,12.)
ZS=(8.,12.,16.,20.,24.,28.)
PORTS=(7.26,9.09,10.85,12.77,14.61,16.43,18.28,20.12,21.94,23.78,25.61,27.46,29.23)
LAYERS=tuple(int((v-6)//4) for v in PORTS)
PAIRS=list(combinations(range(13),2))
FIT=('B','K','Z','ZK')
ALL=(*FIT,'static_z1','static_z2','uniform')
PHYS=('hit','peak','utility','gap','gap_ratio')
ELEC=('mdae','mae','p90')
CASES=list(product(XS,ZS))
TOL=1e-10


def check(ok,*msg):
    if not ok:
        raise ArithmeticError(msg)


def close(a,b):
    gap=abs(float(a)-float(b))
    check(gap<TOL,'value mismatch',a,b)
    return gap


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def gauss(mid,c,width):
    u=(mid-c-2)/(m.sqrt(2)*width)
    v=(mid-c+2)/(m.sqrt(2)*width)
    return width*m.sqrt(m.pi/2)*(m.erf(v)-m.erf(u))/4


def interval(mid,a,b):
    def F(x):
        return x*.5*m.erfc(-x/(.45*m.sqrt(2)))+.45*m.exp(-.5*(x/.45)**2)/m.sqrt(2*m.pi)
    left,right=mid-2,mid+2
    return (F(right-a)-F(left-a)-F(right-b)+F(left-b))/4


def means(x,z):
    # Single closed integral over the full 4 m square, not four block averages.
    peak_at_centre=100*m.log(1.25)*gauss(7,x,2.2)*gauss(5,5,1.1)
    return [peak_at_centre*gauss(mid,z,2.) for mid in ZS]


def profile(policy,b):
    local=gauss(7,2.,1.25)*gauss(5,5.,1.25)
    result=[]
    for layer in LAYERS:
        a=interval(ZS[layer],7.,14.6)
        d=interval(ZS[layer],14.6,22.2)
        choices={'B':[1,a+d],'K':[1,a+d,local*(a+d)],'Z':[1,a,d],
                 'ZK':[1,a,d,local*a,local*d],'static_z1':[a],'static_z2':[d],'uniform':[0]}
        result.append(m.fsum(u*v for u,v in zip(choices[policy],b,strict=True)))
    return result


def actions(v):
    x=[round(a,8) for a in v]
    return [(i,j) for i,j in PAIRS if min(x[i],x[j])>=max(w for k,w in enumerate(x) if k not in (i,j))]


def score(pairs,truth):
    peak=max(truth)
    y=[max(truth[LAYERS[i]],truth[LAYERS[j]]) for i,j in pairs]
    val=fmean(y)
    return dict(hit=y.count(peak)/len(y),peak=peak,utility=val,gap=peak-val,gap_ratio=1-val/peak)


def case(r):
    return (float(r['x']),float(r['z']))


def verify(out):
    info=json.loads((out/'checks.json').read_text())
    check(info['script']==sha(HERE/'layers.py') and info['protocol']==sha(HERE/'PLAN.md'),'source pin')
    check(PORTS==tuple(info['diagnostics']['port_depths']),'ports')
    data={}
    for name,h in info['hashes'].items():
        file=out/name
        check(sha(file)==h,'CSV hash',name)
        with file.open(encoding='utf8',newline='') as f:
            rows=list(csv.DictReader(f))
        check(len(rows)==info['rows'][file.stem],name)
        data[file.stem]=rows
    check(len(data)==10 and len(data['folds'])==720 and len(data['irls'])==24,'coverage')
    check(all(float(r['max_field_delta'])<1.e-6 for r in data['irls']),'IRLS deviations')
    fields={case(r):r for r in data['truth']}
    fitted={(case(r),r['model']):r for r in data['profiles']}
    choices={(case(r),r['policy']):r for r in data['decisions']}
    labels=[n for n in data['truth'][0] if n.startswith('mls_')]
    check(len(labels)==13 and len(fitted)==120 and len(choices)==210 and len(fields)==30,'row counts')
    max_profile=max_true=0.
    derived={}
    for spec in CASES:
        truth=means(*spec)
        target=fields[spec]
        close(target['peak'],max(truth))
        check(int(target['peak_layer_1based'])==truth.index(max(truth))+1,'peak depth')
        for i,t in enumerate(truth,1):
            max_true=max(max_true,close(target['L'+str(i)],t))
        for j,key in enumerate(labels):
            max_true=max(max_true,close(target[key],truth[LAYERS[j]]))
        for policy in ALL:
            row=choices[spec,policy]
            if policy in FIT:
                obs=fitted[spec,policy]
                model=profile(policy,json.loads(obs['physical_coefficients']))
                for j,key in enumerate(labels):
                    max_profile=max(max_profile,close(obs[key],model[j]))
                folds=[r for r in data['folds'] if case(r)==spec and r['model']==policy]
                check(sorted(int(r['fold']) for r in folds)==list(range(1,7)) and
                      all(int(r['n_test'])==397 for r in folds),'folds')
                elec={k:fmean(float(r[k]) for r in folds) for k in ELEC}
            else:
                model=profile(policy,[1.])
                elec={}
            opts=actions(model)
            check([tuple(pair) for pair in json.loads(row['port_pairs_zero_based'])]==opts and
                  int(row['n_pairs'])==len(opts),spec,policy,'tie rule')
            if spec[0]==7 and policy in FIT:
                check(opts==[(11,12)],'central counterexample')
            stats={**elec,**score(opts,truth)}
            for key,value in stats.items():
                close(row[key],value)
            derived[spec,policy]=stats
    for r in data['summary']:
        inds=[item for item in CASES if r['group']=='all' or
              (r['group']=='x' and float(r['value'])==item[0]) or
              (r['group']=='z' and float(r['value'])==item[1])]
        check(int(r['n'])==len(inds),'group')
        for key in derived[inds[0],r['policy']]:
            close(r[key],fmean(derived[i,r['policy']][key] for i in inds))
    fixed={}
    for a,b in PAIRS:
        records=[score([(a,b)],means(*idx)) for idx in CASES]
        fixed[PORTS[a],PORTS[b]]={k:fmean(r[k] for r in records) for k in PHYS}
    for r in data['fixed_pairs']:
        stats=fixed[float(r['depth1']),float(r['depth2'])]
        for key,value in stats.items():
            close(r[key],value)
        for key in ('gap','gap_ratio'):
            low=min(t[key] for t in fixed.values())
            check(int(r['hindsight_min_'+key])==(stats[key]<=low+TOL),'hindsight')
    for r in data['minima']:
        def top(key):
            best=min(derived[case(r),v][key] for v in FIT)
            return [v for v in FIT if derived[case(r),v][key]<=best+TOL]
        a,b=top('mdae'),top('gap_ratio')
        check('|'.join(a)==r['electrical'] and '|'.join(b)==r['physical']
              and int(r['disjoint'])==int(set(a).isdisjoint(b)),'minima')
    patterns=Counter()
    for r in data['changes']:
        x,y=r['source'],r['alternative']
        tags=[]
        for key,col in [('mdae','mdae_reduction'),('gap_ratio','gap_ratio_reduction')]:
            g=derived[case(r),x][key]-derived[case(r),y][key]
            close(r[col],g)
            tags.append('tie' if abs(g)<=TOL else 'better' if g>0 else 'worse')
        check(tags==[r['electrical'],r['physical']],'pair signs')
        patterns[x,y,*tags]+=1
    for r in data['cross']:
        check(int(r['n'])==patterns[r['source'],r['alternative'],r['electrical'],r['physical']],'counts')
    print('PASS 10 CSV hashes; 30 synthetic fields; 120 fitted profiles; 720 held-out fold summaries')
    print('PASS 210 actions and utilities; 78 fixed pairs; 84 summaries; 30 minima; 120 matched changes')
    print('Max absolute discrepancy: true profile',max_true,'coefficient readout',max_profile)
    print('PASS all four fixed models chose 27.46 and 29.23 m in all six centred cases')
    return data


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',default='results',help='child of this module')
    args=parser.parse_args()
    out=(HERE/args.results).resolve()
    check(out.parent==HERE,'unexpected results path')
    verify(out)
