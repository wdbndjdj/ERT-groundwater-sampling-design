"""Post-outcome acquisition-identity audit and separately labelled exclusion sensitivity.

The two externally visible stages are independent: channel_mask accepts no
measurements; recomputation uses the frozen mask and never alters an original.
"""
from __future__ import annotations
import argparse
import csv
from collections import Counter
import json
from pathlib import Path
import re
import time

from bounded import HERE, PIN, DATA, check, verify, sha, save, table, putcsv, np, geometry
import compare as cmp
import fluid_check as fc

AMD='920751577129a222002df13f994ef03eb44ddbe19264cb21b772988a340a4f3f'
BASE=HERE/'acquisition'
ORIGINAL=HERE/'comparison'
PREVIOUS=HERE/'fluid'
ANALYSES=('same_keys','new_support')


def lock(strict=True):
    p=HERE/'AMENDMENT_01.md'
    check(sha(p)==AMD==(p.with_suffix('.sha256').read_text().split()[0]),'amendment changed')
    refs=dict(re.findall(r'^- ([\w./]+): ([0-9a-f]{64})$',p.read_text(encoding='utf8'),flags=re.M))
    check(len(refs)==6,'reference hashes')
    if strict:
        for path,h in refs.items():
            check(sha(HERE/path)==h,'changed original: '+path)
    return refs


def read(path):
    with path.open(newline='',encoding='utf8') as f: return list(csv.DictReader(f))


def channel_mask(C,T,drives):
    """Integer acquisition times, channels, nominal AB only. No amplitudes or predicted changes."""
    check(C.shape==T.shape==(1796,165) and drives.shape==(165,2),'clock layout')
    check((np.diff(T.ravel())>=0).all(),'clock order')
    tie=T[:,1:]==T[:,:-1]
    same_ab=(drives[1:]==drives[:-1]).all(1)
    drive_error=tie&~same_ab
    expected=np.column_stack([np.ones(len(C),int),np.where(tie,C[:,:-1]+1,1)])
    invalid=C!=expected
    crossing=T[:-1,-1]==T[1:,0]
    edge=np.r_[False,crossing]|np.r_[crossing,False]
    reject=invalid.any(1)|drive_error.any(1)|edge
    nonreference=(C!=C[0]).any(1)
    passive=nonreference&~reject
    records=[]
    for i in range(len(C)):
        inconsistent=np.flatnonzero(invalid[i])
        changed=np.flatnonzero(C[i]!=C[0])
        ab=np.flatnonzero(drive_error[i])
        records.append(dict(scan=i+1,first_s=T[i,0],mid_s=T[i,82],last_s=T[i,-1],
            layout_delta_count=len(changed),changed_start=int(changed[0]+1) if len(changed) else '',
            changed_end=int(changed[-1]+1) if len(changed) else '',first_channel=int(C[i,0]),
            channel_errors=len(inconsistent),first_wrong_seq=int(inconsistent[0]+1) if len(inconsistent) else '',
            drive_errors=len(ab),first_wrong_pair_start=int(ab[0]+1) if len(ab) else '',
            prev_same_second=int(i>0 and crossing[i-1]),next_same_second=int(i<len(C)-1 and crossing[i]),
            passive_layout_flag=int(passive[i]),quarantine=int(reject[i])))
    check(np.array_equal(np.flatnonzero(reject)+1,np.arange(374,420)),'mask mismatch')
    check(np.array_equal(drive_error.any(1),invalid.any(1)) and
          np.array_equal(invalid.any(1),reject),'independent detector disagreement')
    check(np.array_equal(np.flatnonzero((C[passive]!=C[0]).any(0))+1,np.arange(35,40)),'passive channel changes')
    details=dict(protocol_sha256=PIN,amendment_sha256=AMD,rejected_scans=int(reject.sum()),
        first_scan=int(np.flatnonzero(reject)[0]+1),last_scan=int(np.flatnonzero(reject)[-1]+1),
        same_clock_drive_errors=int(drive_error.sum()),channel_errors=int(invalid.sum()),
        same_clock_across_boundaries=int(crossing.sum()),rejected_in_bins=dict(Counter(str(k) for k in T[reject,82]//43200+1)),
        passive_layout_only=int(passive.sum()),reference_layout=int((~nonreference).sum()),
        rejected_first_h=float(T[reject].min()/3600),rejected_last_h=float(T[reject].max()/3600))
    return reject,records,details


def acquire():
    verify('sequence.csv','observations.npz')
    with np.load(DATA/'observations.npz',allow_pickle=False) as x:
        C=x['channel'].astype(int)
        T=x['relative_s']
    drives=np.array([[int(r['a']),int(r['b'])] for r in table('sequence.csv')])
    reject,records,details=channel_mask(C,T,drives)
    putcsv(BASE/'scan_audit.csv',records)
    details['mask_sha256']=sha(BASE/'scan_audit.csv')
    save(BASE/'mask.json',details)
    print('instrument mask',details,flush=True)
    return reject


def sensitivity_y(op,seq,line,reject):
    verify('scans.csv')
    with np.load(DATA/'observations.npz',allow_pickle=False) as x:
        r=x['resistance_ohm'][:,seq-1]
        T=x['relative_s']
    check(not reject[:99].any(),'rejected baseline')
    valid=np.isfinite(r)&(r*op['solid']['R'][None,:]>0)
    complete=~reject & ((T[:,0]>=0)&(T[:,-1]<72*3600) | (T[:,0]>=72*3600))
    check(complete.sum()==1695-reject.sum(),'complete support')
    support=[]
    def med(ix,name):
        ok=(valid[ix].sum(0)*5 >= 4*len(ix))
        check(len(ix)>0,'empty bin')
        val=np.full(r.shape[1],np.nan)
        a=r[np.ix_(ix,ok)]
        with np.errstate(divide='ignore',invalid='ignore'):
            v=np.where(valid[np.ix_(ix,ok)],100*np.log(abs(a)),np.nan)
        val[ok]=np.nanmedian(v,axis=0)
        support.append(dict(endpoint=name,scans=len(ix),first_scan=int(ix[0]+1),last_scan=int(ix[-1]+1),
            first_mid_s=int(T[ix[0],82]),last_mid_s=int(T[ix[-1],82]),
            invalid_readings=int((~valid[ix]).sum()),**{f'n_{v}':int(sum(ok&(line==j))) for j,v in enumerate(cmp.FOLDS)}))
        return val
    ref=med(np.arange(99),'reference')
    first=med(np.arange(49),'early_pre')
    last=med(np.arange(50,99),'late_pre')
    Y=[last-first]
    seen=[]
    for b in range(1,26):
        slots=np.flatnonzero(complete&(T[:,82]//43200==b-1))
        Y.append(med(slots,f'bin_{b:02d}')-ref)
        seen.extend(slots)
    check(np.array_equal(seen,np.flatnonzero(complete)),'retained scans missing')
    y=np.array(Y)
    fresh=np.isfinite(y).all(0)&op['solid']['eligible']
    joined=fresh&op['plain']['eligible']&(op['solid']['R']*op['plain']['R']>0)
    check(np.array_equal(joined,fresh),'new solver mismatch')
    old=read(ORIGINAL/'eligibility.csv')
    check(np.array_equal(seq,[int(r['seq']) for r in old]),'key order')
    same=np.array([r['main']=='1' for r in old])&fresh
    putcsv(BASE/'time_support.csv',support)
    putcsv(BASE/'key_support.csv',[dict(seq=int(s),line=cmp.FOLDS[line[i]],
        original=int(old[i]['main']),same_keys=int(same[i]),new_support=int(fresh[i]),
        invalid_retained=int((~valid[~reject,i]).sum()),invalid_quarantined=int((~valid[reject,i]).sum()))
        for i,s in enumerate(seq)])
    info=dict(original=sum(r['main']=='1' for r in old),same_keys=np.bincount(line[same],minlength=4),
              new_support=np.bincount(line[fresh],minlength=4),retained_scans=int(complete.sum()),
              on_count=sum(r['scans'] for r in support[3:9]),off_count=sum(r['scans'] for r in support[9:]),
              total_flagged_readings_after=int((~valid[~reject]).sum()),added_configuration_ids=seq[fresh&~same])
    save(BASE/'support.json',info)
    print('after removal',info,flush=True)
    check(min(info['same_keys'])>=5 and min(info['new_support'])>=5,'insufficient support')
    return y,same,fresh


def verify_stability(out,settings):
    orig=read(ORIGINAL/'prediction_index.csv')
    new=read(out/'prediction_index.csv')
    check(orig==new,'same-key prediction task mismatch')
    same=0;maxerr=0.
    with np.load(ORIGINAL/'sealed_predictions.npz',allow_pickle=False) as prediction0, \
            np.load(out/'sealed_predictions.npz',allow_pickle=False) as prediction1:
        check(set(prediction0.files)==set(prediction1.files),'prediction names changed')
        for name in prediction0.files:
            i=int(name.split('_',1)[0])
            if int(orig[i]['bin']) in (4,5):continue
            v0=prediction0[name];v1=prediction1[name]
            check(v0.shape==v1.shape,'seal shape changed')
            maxerr=max(maxerr,float(np.max(abs(v0-v1))))
            same+=1
    check(maxerr<=1e-10,'unexpected difference outside affected bins')
    return dict(identical_or_tolerance_unmodified_arrays=same,max_error_unmodified=maxerr)


def sensitivity_fit(mode,mask,Y,ops,q,seq,line,barriers):
    directory=BASE/mode
    directory.mkdir(exist_ok=True)
    cmp.OUT=directory
    U,G,H,centers=cmp.bank(barriers)
    d=cmp.design(q,seq,ops['solid'],U,G,H,centers)
    fine=cmp.design(q,seq,ops['solid'],U,G,H,centers,True)
    plain=cmp.design(q,seq,ops['plain'],U,G,H,centers)
    splits,records=cmp.split_records(q,line,mask)
    putcsv(directory/'splits.csv',records)
    fits=[]
    for setting,model,rule in [('main',d,'nested'),('plain',plain,'nested'),('refined',fine,'fixed'),
                                ('no_nuisance',d,'no_nuisance')]:
        for b in range(26):
            for k,(tr,te,inner) in enumerate(splits):
                obj=cmp.fit(model,tr,te,inner,Y[b,tr].copy(),rule)
                obj['fold']=k
                fits.append((setting,b,tr,te,obj))
        print(mode,setting,'fitted',flush=True)
    for b in range(26):
        tr=np.flatnonzero(mask&(line==0))
        for k in (1,2,3):
            te=np.flatnonzero(mask&(line==k))
            obj=cmp.fit(d,tr,te,None,Y[b,tr].copy(),'direction')
            obj['fold']=k
            fits.append(('A_to_cross',b,tr,te,obj))
    seal=cmp.save_predictions(directory,fits)
    components=cmp.evaluate(fits,Y,U,G,centers)
    audit=dict(protocol_sha256=PIN,amendment_sha256=AMD,code_sha256=sha(__file__),
        sealed_prediction_sha256=seal,field_sha256=sha(directory/'held_fields.npz'),
        n_fits=sum(r[-1]['nfits'] for r in fits),max_relative_grad=max(r[-1]['relative_grad'] for r in fits),
        max_iterations=max(r[-1]['iterations'] for r in fits),common_keys=int(mask.sum()),
        shared_electrodes=0,mask_sha256=sha(BASE/'scan_audit.csv'))
    if mode=='same_keys':audit.update(verify_stability(directory,fits))
    save(directory/'audit.json',audit)
    for r in components:
        if r['setting']=='main':
            print(mode,r['phase'],*[round(r[k],5) for k in ('B','K','F','M','total_BK_in_B_pct','direct_K_vs_F_pct')])


def new_embedded(t,contrast,reject,out):
    """Same +/-15 min rule as original, but quarantined acquisitions never count."""
    seq=[r for r in table('sequence.csv') if r['kind']=='embedded']
    with np.load(DATA/'observations.npz',allow_pickle=False) as a:
        R=a['resistance_ohm'];T=a['relative_s']
    pairs=[];channel=[]
    for s in seq:
        k=int(s['seq'])-1
        station=s['well'];depth=float(s['depth_m'])
        valid=(R[:,k]>0)&np.isfinite(R[:,k])
        refidx=valid[:99]
        check(refidx.sum()*5>=4*99,'embedded pre')
        ref=float(np.median(100*np.log(R[:99,k][refidx])))
        x=[];y=[]
        for rnd,h in t.items():
            nearby=abs(T[:,k]-h*3600)<=900+1.e-6
            keep=nearby&~reject
            selected=keep&valid
            key=(rnd,station,depth)
            if key not in contrast: verdict='no_ec_pair'
            elif not selected.any() or 5*selected.sum()<4*keep.sum(): verdict='no_embedded_window'
            else:
                verdict='ok'
                x.append(contrast[key][0])
                y.append(ref-float(np.median(100*np.log(R[selected,k]))))
            pairs.append(dict(seq=k+1,well=station,depth_m=depth,round=rnd,t_h=h,
                quarantined=int((nearby&reject).sum()),kept=int(keep.sum()),valid=int(selected.sum()),status=verdict))
        rho,why=fc.scalar_rank(x,y,6)
        channel.append(dict(seq=k+1,well=station,depth_m=depth,baseline_count=int(refidx.sum()),pairs=len(x),
                            rho=rho,status=why))
    if out is not None:
        putcsv(out/'embedded_channels.csv',channel)
        putcsv(out/'embedded_coverage.csv',pairs)
    return channel


def fluid(reject):
    dest=BASE/'fluid'
    dest.mkdir(exist_ok=True)
    t,contrast=fc.read_ec()
    # Confirm that the independently recoded temporal check reproduces the original when unmasked.
    initial=new_embedded(t,contrast,np.zeros_like(reject),None)
    original=read(PREVIOUS/'embedded_channels.csv')
    check(all(int(b['pairs'])==a['pairs'] and abs(float(b['rho'])-a['rho'])<1e-12
              for a,b in zip(initial,original,strict=True)),'temporal recreation')
    channels=new_embedded(t,contrast,reject,dest)
    audit=dict(amendment_sha256=AMD,embedded_pairs=sum(r['pairs'] for r in channels),fluid_pairs=len(contrast),
        aggregate=fc.summarize([r['rho'] for r in channels]),reproduces_original_unmasked=True)
    with np.load(DATA/'observations.npz',allow_pickle=False) as z:
        T=z['relative_s']
    gaps=[dict(round=rnd,t_h=h,bin=int(h//12+1),
               in_quarantine_time=int(T[reject].min()<=h*3600<=T[reject].max()),
               nearest_retained_mid_min=float(abs(T[~reject,82]-h*3600).min()/60))
          for rnd,h in t.items()]
    putcsv(dest/'ec_time_coverage.csv',gaps)
    audit['rounds_in_quarantine_time']=[r['round'] for r in gaps if r['in_quarantine_time']]
    for mode in ANALYSES:
        fc.CMP=BASE/mode
        fc.OUT=BASE/mode
        fc.surface(t,contrast)
    save(dest/'audit.json',audit)
    print('masked embedded',audit,flush=True)


def main(audit_only=False):
    start=time.perf_counter()
    refs=lock()
    BASE.mkdir(exist_ok=True)
    reject=acquire()
    xyz,q,seq,line,barriers=geometry()
    op=cmp.operators(xyz,q,seq,line)
    Y,same,fresh=sensitivity_y(op,seq,line,reject)
    if audit_only: return
    for mode,mask in zip(ANALYSES,(same,fresh),strict=True):
        sensitivity_fit(mode,mask,Y,op,q,seq,line,barriers)
    fluid(reject)
    check(lock()==refs,'original hashes changed')
    save(BASE/'audit.json',dict(protocol_sha256=PIN,amendment_sha256=AMD,code_sha256=sha(__file__),
        originals_verified=refs,seconds=time.perf_counter()-start))
    print('audit and sensitivity complete',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit-only',action='store_true')
    main(parser.parse_args().audit_only)

