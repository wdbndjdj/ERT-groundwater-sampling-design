"""Independent verification of Maryland search and score tables without importing the fitter."""
from pathlib import Path
import csv, json, hashlib, math, statistics as s, itertools, argparse, os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[name]='1'
import numpy as np

def ck(ok,msg):
    if not ok: raise ValueError(str(msg))

def load(f):
    with f.open(encoding='utf-8-sig',newline='') as stream: return list(csv.DictReader(stream))

def close(a,b):
    ck(abs(float(a)-float(b))<2e-11,(a,b))

def raw_inputs(root):
    # Use the six reconstructed exports and an independent, set-based mask calculation.
    study=root/'ert_stage2'
    for row in load(root/'q1/bridge_md/inventory.csv'):
        ck(hashlib.sha256((study/row['path']).read_bytes()).hexdigest()==row['release_sha256'],row['path'])
    pairs=[r for r in load(study/'split_audit/pair_folds.csv') if r['pair_class']=='simple']
    idx={r['pair_key']:i for i,r in enumerate(pairs)}
    groups={i:{k for k,r in enumerate(pairs) if int(r['strict_fold'])==i} for i in range(1,6)}
    electrodes=[set(r['pair_key'].replace('|','-').split('-')) for r in pairs]
    mesh={r['pair_key']:r for r in load(study/'results/mesh_filter.csv')}
    valid={e:{} for e in range(1,14)}
    with (study/'data/derived/observations.csv').open(encoding='utf-8-sig',newline='') as stream:
        for r in csv.DictReader(stream):
            key=r['pair_key']
            e=int(r['epoch'][1:])
            if e>13 or key not in idx:continue
            m=mesh[key]
            if m['kept_pde']!='1' or float(m['cancellation'])<.01:continue
            if float(r['in_ma'])<1 or abs(float(r['vp_mv']))<1:continue
            res=float(r['r_canonical_ohm'] or 'nan')
            if res*float(m['unit_halfspace'])>0:
                valid[e].setdefault(idx[key],[]).append(100*math.log(abs(res)))
    yt={}
    for e in (3,4,5,9,10,11,12):
        a,b=valid[e-1],valid[e+1]
        yt[e]={i:s.mean(b[i])-s.mean(a[i]) for i in a.keys()&b.keys() if len(a[i])==len(b[i])==2}
    common=set.intersection(*(set(v) for v in yt.values()))
    ck(len(common)==1810,'common mask')
    return groups,electrodes,yt,common

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder',type=Path)
    ap.add_argument('--study',type=Path,help='Optional staged rebuild containing ert_stage2/ and q1/')
    a=ap.parse_args()
    root=a.folder
    if a.study:groups,el,yobs,common=raw_inputs(a.study)
    def purge(base,denied):
        block=set().union(*(el[i] for i in denied))
        return {j for j in base if not (el[j]&block)}
    def digest(ids):return hashlib.sha256(np.array(sorted(ids),dtype='<i8').tobytes()).hexdigest()
    with np.load(root/'audit_arrays.npz',allow_pickle=False) as a0:
        xyz,loss,test,y,pred,sizes=[a0[k] for k in ('coord','loss','test_row','truth','pred','lengths')]
    expected=list(itertools.product(range(1,14),range(1,15),(.35,1.075,1.75,2.925)))
    expected.extend((10.43754,10.74988,z) for z in (1.75,.35,1.075,2.925))
    ck(np.array_equal(xyz,expected),'candidate identity')
    ck(loss.shape==(70,4,732) and pred.shape==(26124,5) and len(sizes)==70,'audit shape')
    ck(all(np.isfinite(v).all() for v in (loss,y,pred)),'non-finite value')
    choices=load(root/'folds.csv')
    splits=load(root/'splits.csv')
    stats=load(root/'summary.csv')
    ck((len(choices),len(splits),len(stats))==(280,280,14),'row counts')
    off=0
    gaps=[]
    for t,(pop,e) in enumerate(itertools.product(('intersection','endpoints'),(3,4,5,9,10,11,12))):
        hdr=stats[t]
        ck([hdr['support'],hdr['epoch']]==[pop,f't{e:02d}'],'summary order')
        totals={n:[] for n in (728,732,182,183)}
        scored=set()
        if a.study:mask=common if pop=='intersection' else set(yobs[e])
        for i in range(5):
            job=5*t+i
            section=slice(off,off+sizes[job])
            off+=sizes[job]
            obs=y[section]
            rows=test[section].tolist()
            ck(len(set(rows))==len(rows) and scored.isdisjoint(rows),'test overlap')
            scored.update(rows)
            if a.study:
                eligible=purge(set(range(len(el))),groups[i+1])
                ck(rows==sorted(mask&groups[i+1]),'test mask')
                for j,id0 in enumerate(rows): close(obs[j],yobs[e][id0])
                for h,g in enumerate(sorted(set(groups)-{i+1})):
                    split=splits[4*job+h]
                    val=eligible&groups[g]
                    fit=purge(eligible,val)
                    sets=(eligible&mask,groups[i+1]&mask,fit&mask,val&mask)
                    ck([digest(v) for v in sets]==[split[z] for z in ('tr','te','fit','val')],'fold masks')
                    ck([len(v) for v in sets]==[int(split[z]) for z in ('ntr','nte','nfit','nval')],'fold sizes')
                    ck((split['support'],split['epoch'],int(split['fold']),int(split['inner']))==(pop,hdr['epoch'],i+1,g),'split id')
            values=[s.median(abs(float(u)-float(v)) for u,v in zip(obs,col)) for col in pred[section].T]
            L=[s.fmean(x) for x in loss[job].T]
            winners={728:0}
            for l,n in enumerate(totals):
                chosen=choices[4*job+l]
                ck((chosen['support'],chosen['epoch'],int(chosen['fold']),int(chosen['n']))==(pop,hdr['epoch'],i+1,n),'fold id')
                cand=[j for j,xyz0 in enumerate(expected) if (n in (732,183) or j<728) and (n>183 or xyz0[2]==1.75)]
                ck(len(cand)==n,'candidate subset')
                rank=sorted(cand,key=lambda j:(L[j],j))
                w=rank[0]
                ck(int(chosen['winner'])==w and int(chosen['n_test'])==len(rows),'winner or test size')
                ck(tuple(float(chosen[z]) for z in ('x','y','depth'))==expected[w],'selected coordinates')
                ck(chosen['rank_K']==(str(rank.index(728)+1) if 728 in rank else ''),'K rank')
                ck(int(chosen['chose_xy'])==(w>=728) and int(chosen['chose_K'])==(w==728),'K flags')
                gap=L[rank[1]]-L[w]
                gaps.append(gap)
                close(gap,chosen['gap'])
                ck(gap>1e-10 and int(chosen['near_min'])==1,'tied inner minimum')
                if w in winners: ck(np.array_equal(pred[section,l+1],pred[section,winners[w]]),'prediction consistency')
                winners[w]=l+1
                k,f=values[0],values[l+1]
                close(k,chosen['K']); close(f,chosen['F']); close(f-k,chosen['delta'])
                totals[n].append((k,f,w))
        ck(len(scored)==int(hdr['rows']),'test size')
        if a.study:ck(scored==mask,'mask coverage')
        for n,v in totals.items():
            k,f,w=zip(*v)
            close(s.fmean(k),hdr['K']); close(s.fmean(f),hdr[f'F{n}'])
            close(100*(1-s.fmean(k)/s.fmean(f)),hdr[f'gain{n}_pct'])
            ck(sum(i+1e-10<j for i,j in zip(k,f))==int(hdr[f'K_win{n}']),'wins')
            ck(sum(abs(i-j)<=1e-10 for i,j in zip(k,f))==int(hdr[f'tie{n}']),'ties')
            ck(sum(j>=728 for j in w)==int(hdr[f'XY{n}']),'xy wins')
    ck(off==26124 and off==len(y)==len(test),'observation count')
    receipt=json.loads((root/'checks.json').read_text())
    close(receipt['min_gap'],min(gaps))
    ck(receipt['outer_jobs']==70 and receipt['inner_groups']==280 and receipt['max_new_gradient']<1e-8,'fit checks')
    print(f'PASS 14 masks/windows, 70 outer folds, {len(gaps)} selections, {off} scored rows, minimum gap {min(gaps):.12g}')
    if a.study: print('PASS independent response, eligibility and electrode split reconstruction from the staged study')
if __name__=='__main__': main()
