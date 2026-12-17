"""Independent handheld fluid EC and embedded transfer checks, after surface predictions freeze.

Neither measurements nor their ranks return to the surface pipeline. Archive EC
units are used without imputation or a temperature-compensation assumption.
"""
from __future__ import annotations
from collections import defaultdict
import json

from bounded import HERE, DATA, PARAM, EDGES, PIN, check, np, putcsv, save, sha, table, verify
from scipy.stats import spearmanr

CMP=HERE/'comparison'
OUT=HERE/'fluid'
PERIODS=['on','off_early','off_late','off_all']
DEPTHS=[.16,.26,.36]


def group(t):
    return 'on' if t<72 else 'off_early' if t<144 else 'off_late'


def active(label,requested):
    return label==requested or (requested=='off_all' and label.startswith('off_'))


def valid_ec(r):
    if not r['ec_us_cm']: return False
    return 300<=float(r['ec_us_cm'])<=2000


def scalar_rank(x,y,n):
    x=np.asarray(x,dtype=float)
    y=np.asarray(y,dtype=float)
    check(len(x)==len(y) and np.isfinite(x).all() and np.isfinite(y).all(),'paired finite observations')
    if len(x)<n: return '','insufficient_support'
    if not np.ptp(x) or not np.ptp(y): return '','constant_vector'
    rho=float(spearmanr(x,y).statistic)
    check(np.isfinite(rho),'Spearman rank')
    return rho,'ok'


def summarize(a):
    y=[x for x in a if x!='']
    return dict(eligible=len(y),median_rho=float(np.median(y)) if len(y) else '',
                positive=sum(x>0 for x in y),negative=sum(x<0 for x in y),zero=sum(x==0 for x in y))


def read_ec():
    verify('fec.csv','observations.npz','sequence.csv')
    rows=[r for r in table('fec.csv') if r['kind']=='well']
    ensure_data=len(rows)==44*32*3
    check(ensure_data,'fluid sampling dimensions')
    t={}
    per={}
    for r in rows:
        rnd,well,dep=int(r['round']),r['well'],float(r['depth_m'])
        now=float(r['t_h'])
        t.setdefault(rnd,now)
        check(t[rnd]==now and dep in DEPTHS and (rnd,well,dep) not in per,'EC grouping')
        per[rnd,well,dep]=r
    check(t[2]==0. and t[1]<0 and all(t[v]>0 for v in range(3,33)),'EC chronology')
    contrast={}
    for key, r in per.items():
        rnd,well,dep=key
        if t[rnd]<=0: continue
        reference=per[2,well,dep]
        if not (valid_ec(r) and valid_ec(reference)):continue
        ec0=float(reference['ec_us_cm'])
        ec1=float(r['ec_us_cm'])
        response=100.*np.log(ec1/ec0)
        xy=(float(r['x_m']),float(r['y_m']))
        coords=(*xy,dep)
        ix=[min(len(a)-2,int(np.searchsorted(a,c,side='right')-1)) for a,c in zip(EDGES,coords)]
        check(min(ix)>=0 and all(0<=v<=a[-1] for v,a in zip(coords,EDGES)),'well out of domain')
        contrast[key]=(float(response),int(np.ravel_multi_index(ix,PARAM)))
    return {r:t[r] for r in range(3,33)},contrast


def surface(t,contrast):
    audit=json.loads((CMP/'audit.json').read_text(encoding='utf8'))
    check(audit['protocol_sha256']==PIN and audit['field_sha256']==sha(CMP/'held_fields.npz'),'unsealed fields')
    with np.load(CMP/'held_fields.npz',allow_pickle=False) as a:
        fields=np.mean(a['fields'],axis=1)
        names=a['names'].tolist()
    check(names==['K','F','line_B','mirror'] and fields.shape==(26,4,960),'field dimensions')
    records=[]
    for rnd,h in t.items():
        epoch=int(h//12)+1
        check(1<=epoch<=25,'outside bin')
        for depth in DEPTHS:
            matched=[v for (rs,well,d),v in contrast.items() if rs==rnd and d==depth]
            e=np.array([v[0] for v in matched],float)
            blocks=np.array([v[1] for v in matched],int)
            for k,name in enumerate(names):
                score,reason=scalar_rank(e,fields[epoch,k,blocks],8)
                records.append(dict(round=rnd,t_h=h,phase=group(h),bin=epoch,depth_m=depth,model=name,
                                    n_wells=len(matched),n_blocks=len(set(blocks)),rho=score,status=reason))
    summary=[]
    for label in PERIODS:
        for depth in DEPTHS:
            for name in names:
                rs=[r for r in records if active(r['phase'],label) and r['model']==name and r['depth_m']==depth]
                summary.append(dict(phase=label,depth_m=depth,model=name,rounds=len(rs),
                                    n_pairs=sum(r['n_wells'] for r in rs),**summarize([r['rho'] for r in rs])))
    putcsv(OUT/'spatial_rounds.csv',records)
    putcsv(OUT/'spatial_summary.csv',summary)
    return summary


def embedded(t,contrast):
    nested=[s for s in table('sequence.csv') if s['kind']=='embedded']
    check(len(nested)==12,'nested quadripoles')
    with np.load(DATA/'observations.npz',allow_pickle=False) as a:
        R=a['resistance_ohm']
        sec=a['relative_s']
    channels=[];pairs=[]
    for s in nested:
        i=int(s['seq'])-1
        depth=float(s['depth_m']);well=s['well']
        good=np.isfinite(R[:,i])&(R[:,i]>0)
        baseline=good[:99]
        ec=[];rt=[]
        check(int(baseline.sum())*5>=4*99,'no valid embedded reference')
        ref=float(np.median(100*np.log(R[:99,i][baseline])))
        for rnd,h in t.items():
            ix=abs(sec[:,i]-h*3600)<=900+1e-6
            take=ix&good
            key=(rnd,well,depth)
            reason='ok'
            if key not in contrast: reason='no_ec_pair'
            elif not take.any() or take.sum()*5<ix.sum()*4: reason='no_embedded_window'
            else:
                obs,block=contrast[key]
                trace=ref-float(np.median(100*np.log(R[take,i])))
                ec.append(obs);rt.append(trace)
            pairs.append(dict(seq=i+1,well=well,depth_m=depth,round=rnd,t_h=h,phase=group(h),
                valid_in_window=int(take.sum()),total_in_window=int(ix.sum()),status=reason))
        rho,reason=scalar_rank(ec,rt,6)
        channels.append(dict(seq=i+1,well=well,depth_m=depth,baseline_count=int(baseline.sum()),pairs=len(ec),
                             rho=rho,status=reason))
    putcsv(OUT/'embedded_coverage.csv',pairs)
    putcsv(OUT/'embedded_channels.csv',channels)
    return channels


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    t,contrast=read_ec()
    summary=surface(t,contrast)
    channels=embedded(t,contrast)
    audit=dict(protocol_sha256=PIN,code_sha256=sha(__file__),held_fields_sha256=sha(CMP/'held_fields.npz'),
        positive_rounds=len(t),fluid_pairs=len(contrast),depth_counts={str(z):sum(k[2]==z for k in contrast) for z in DEPTHS},
        embedded_pairs=sum(r['pairs'] for r in channels),channels=len(channels),
        embedded_aggregate=summarize([r['rho'] for r in channels]))
    save(OUT/'audit.json',audit)
    print(json.dumps(audit,indent=2))
    for r in summary:
        if r['model'] in ('K','F'): print(r['phase'],r['depth_m'],r['model'],r['eligible'],r['median_rho'])


if __name__=='__main__':main()

