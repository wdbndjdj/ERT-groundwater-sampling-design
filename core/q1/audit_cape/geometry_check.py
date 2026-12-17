"""Rebuild conditional support from ABMN, signed R, grid raw homogeneous transfers.
Inputs: external_na/derived tables, Cape operator q/xyz/raw/S only.
Outputs of cape_data are not used to construct support, grouping or labels.
"""
from collections import Counter
from itertools import combinations
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
A = ROOT.parent/'external_na'/'derived'
G = ROOT.parent/'cape'
SAVED = G/'runs'/'fixed_primary_1.25_nested'
C = G/'eligibility'
pairs = list(combinations(range(1,5),2))

def identical(x,y):
    np.testing.assert_array_equal(np.asarray(x),np.asarray(y))
def sha(b): return hashlib.sha256(b).hexdigest()
def canonical(values):
    a,b,m,n=map(int,values)
    tx=tuple(sorted((a,b))); rx=tuple(sorted((m,n)))
    return min(tx,rx)+max(tx,rx), (1 if tx<rx else -1), (1 if (a<b)==(m<n) else -1)
def green(q,xyz):
    # Independently sum all 8 signed contributions for each row.
    out=np.zeros(len(q)); unsigned=out.copy()
    for s,r,sign in [(0,2,1),(1,3,1),(1,2,-1),(0,3,-1)]:
        for image in (1,-1):
            d=xyz[q[:,s]]*[1.,1.,image]-xyz[q[:,r]]
            rinv=np.sum(d*d,axis=1)**(-.5)
            out += sign*rinv
            unsigned += rinv
    return out/(4*np.pi), abs(out)/unsigned

class Design:
    def __init__(self):
        el=pd.read_csv(A/'electrodes.csv').sort_values('electrode_id')
        geom=pd.read_csv(A/'geometry.csv').sort_values('row_id')
        obs=pd.read_csv(A/'resistance.csv',float_precision='round_trip').set_index('row_id').sort_index()
        meta=pd.read_csv(A/'surveys.csv').set_index('survey_id')
        identical(el.electrode_id,np.arange(1,97)); identical(geom.row_id,np.arange(1,7201))
        identical(geom.row_id,obs.index); identical(obs.columns,meta.index)
        xyz=el[['x_m','y_m','depth_m']].to_numpy()
        w=el.well_id.to_numpy()
        orig=geom[list('ABMN')].to_numpy()-1
        keys,direction,polarity=map(np.array,zip(*(canonical(v) for v in orig)))
        self.q,inv,mult=np.unique(keys,return_inverse=True,return_counts=True,axis=0)
        inv=inv.ravel()
        self.size=len(self.q)
        self.mult=mult
        identical(inv+1,geom.key_id); identical(mult[inv],geom.multiplicity)
        identical(direction,geom.direction); identical(polarity,geom.polarity)
        identical(keys+1,geom[['key_a','key_b','key_m','key_n']])
        reciprocal=geom.reciprocal_row_id.to_numpy()-1
        identical(np.arange(len(inv)),reciprocal[reciprocal])
        identical(inv,inv[reciprocal]); identical(direction,-direction[reciprocal])
        identical(orig[:,[2,3,0,1]],orig[reciprocal])
        self.well=w[self.q]
        self.fold_id=np.array([pairs.index(tuple(sorted(set(row))))+1 if len(set(row))==2 else 0 for row in self.well])
        code=4*(w-1)+(xyz[:,2].astype(int)-7)//6
        self.band=np.bitwise_or.reduce(1<<code[self.q],axis=1)
        self.E=np.zeros((self.size,len(el)))
        self.E[np.arange(self.size)[:,None],self.q]=.25
        identical(self.E.sum(1),np.ones(self.size))
        means=[]
        for sign in (-1,1):
            z=direction==sign
            n=np.bincount(inv[z]); identical(n*2,mult)
            means.append(np.bincount(inv[z],np.flatnonzero(z)+1)/n)
        u,v=(np.sort(np.stack(means),axis=0)-1)*2/7199-1
        self.order=np.column_stack([u,v,u*u,v*v,u*v])
        g,ratio=green(self.q,xyz)
        raw_g,_=green(orig,xyz)
        np.testing.assert_allclose(raw_g,g[inv]*polarity,rtol=1e-12,atol=1e-15)
        np.testing.assert_allclose(raw_g,geom.halfspace_g_per_m,rtol=1e-12,atol=1e-15)
        with np.load(G/'operators'/'primary.npz') as f:
            identical(self.q,f['q']); identical(xyz,f['xyz'])
            raw=f['raw']; self.S=f['S']
        err=abs(raw/g-1)
        self.machine=(ratio>=.01)&(err<=.25)&(raw/g>0)
        R=obs.to_numpy()
        signerr=np.sign(R)!=np.sign(raw_g[:,None])
        nonzero=np.isfinite(R)&(R!=0)
        identical((R<0).sum(0),meta.n_negative)
        identical((R==0).sum(0),meta.n_zero)
        identical((signerr & nonzero).sum(0),meta.n_sign_mismatch)
        mask=nonzero & (~signerr)
        valid=np.ones((self.size,len(meta)),bool)
        np.logical_and.at(valid,inv,mask)
        values=np.zeros(valid.shape)
        np.add.at(values,inv,100*np.log(np.where(nonzero,abs(R),1.0)))
        values/=mult[:,None]
        values[~valid]=np.nan
        assert list(meta.index[:2])==['bg0627_0628','bg0711_0715']
        flagged=np.any(np.stack([np.all(R[i*1200:(i+1)*1200]==R[j*1200:(j+1)*1200],axis=0)
                           for i,j in combinations(range(6),2)]),axis=0)|(signerr.mean(0)>.01)
        self.flagged=list(meta.index[flagged])
        assert self.flagged==['t0721_1','t0723_1']
        self.common=self.machine & valid[:,1:][:,~flagged[1:]].all(1)
        self.eligible={}; self.y={}; self.meta={}
        for ix in [0]+list(range(2,len(meta))):
            name='pre' if ix==0 else meta.index[ix]
            day=(pd.Timestamp(meta.iloc[ix].file_date_from)-pd.Timestamp('2002-07-16')).days if ix else -1
            phase='pre' if ix==0 else 'near' if day<3 else 'passage' if day<6 else 'late'
            self.meta[name]=(day,phase,int(flagged[ix]))
            allowed=self.machine & valid[:,1] & valid[:,ix]
            self.eligible[name,'endpoint']=allowed
            self.eligible[name,'fixed']=allowed & self.common
            self.y[name]=values[:,ix]-values[:,1] if ix else values[:,1]-values[:,0]
        self.report=dict(keys=self.size,counts=dict(Counter(map(int,mult))),records=int(R.size),
                         direction_count=dict(Counter(map(int,direction))),polarity_count=dict(Counter(map(int,polarity))),
                         resistance_zero=int((R==0).sum()),wrong_nonzero_sign=int((signerr&nonzero).sum()), 
                         max_signed_halfspace_g_diff=float(np.max(abs(raw_g-geom.halfspace_g_per_m))),
                         max_uniform_relative_error=float(err.max()),nonpositive_correction=int((raw/g<=0).sum()),
                         cancelled=int((ratio<.01).sum()),accepted_geometry=int(self.machine.sum()),
                         shared=int(self.common.sum()),shared_cross=int((self.common&(self.fold_id>0)).sum()),
                         flags=self.flagged,S_uniform_error_accepted=float(np.max(abs(self.S[self.machine].sum(1)+1))),
                         S_excluded_nonzero_entries=int(np.count_nonzero(self.S[~self.machine])))
        self.groups={}
        for k,testpair in enumerate(pairs,1):
            trpool=np.flatnonzero(~np.any(np.isin(self.well,testpair),axis=1))
            testpool=np.flatnonzero(self.fold_id==k)
            self.groups[k]=(trpool,testpool,[])
            for ugroup in np.unique(self.band[trpool]):
                validation=trpool[self.band[trpool]==ugroup]
                # crucial: purge using all validation electrodes, prior to any measured filtering
                purge=np.unique(self.q[validation])
                training=trpool[np.all(self.E[trpool[:,None],purge]==0,axis=1)]
                assert np.intersect1d(self.q[training],self.q[validation]).size==0
                self.groups[k][2].append((training,validation))
    def split(self,name,k,pop='fixed'):
        eligible=self.eligible[name,pop]
        train,test,groups=self.groups[k]
        tr=train[eligible[train]]; te=test[eligible[test]]
        assert np.isfinite(self.y[name][np.r_[tr,te]]).all()
        assert not np.intersect1d(self.well[tr],self.well[te]).size
        assert not np.intersect1d(self.q[tr],self.q[te]).size
        assert np.all(self.fold_id[te]==k)
        inner=[]
        for fit,val in groups:
            v=val[eligible[val]]
            if not len(v):continue
            t=fit[eligible[fit]]
            assert len(t)>0
            inner.append((t,v))
        identical(np.sort(np.concatenate([v for t,v in inner])),tr)
        return tr,te,inner

def compare(d):
    keys=pd.read_csv(C/'keys.csv').sort_values('key_id')
    for col,arr in [('fold',d.fold_id),('multiplicity',d.mult),('band_code',d.band),
                    ('machine',d.machine),('common',d.common)]:
        identical(keys[col],arr)
    supports=pd.read_csv(C/'supports.csv').set_index(['survey','population'])
    splits=pd.read_csv(C/'splits.csv').set_index(['survey','population','fold'])
    output=[]; hashes=[]
    for (name,pop),ok in d.eligible.items():
        day,phase,flag=d.meta[name]
        n_cross=(ok&(d.fold_id!=0)).sum()
        row=supports.loc[name,pop]
        assert (day,phase,flag)==(row.day,row.phase,row.flag)
        identical([d.size,d.machine.sum(),ok.sum(),n_cross,ok.sum()-n_cross],
                  row[['n_all','n_geom','n_eligible','cross','single']].values)
        tested=[]
        for k in range(1,7):
            tr,te,inner=d.split(name,k,pop); tested.append(te)
            if pop=='fixed':
                with np.load(SAVED/f'{name}_f{k}.npz') as z:
                    identical(tr,z['tr']); identical(te,z['te'])
            r=splits.loc[name,pop,k]
            assert r.test_wells=='-'.join(map(str,pairs[k-1]))
            tn,vn=np.array([(len(t),len(v)) for t,v in inner]).T
            x=[len(tr),len(te),len(inner),min(tn),max(tn),min(vn),max(vn),0]
            cols=['ntr','nte','inner_groups','minfit','maxfit','minval','maxval','shared']
            identical(x,r[cols].values)
            for ids,expected in [(tr,r.tr_hash),(te,r.te_hash)]:
                match=[dtype for dtype in ['<i8','<i4','<u2'] if sha(ids.astype(dtype).tobytes())==expected]
                hashes.append('/'.join(match))
            output.append(dict(survey=name,population=pop,fold=k,validated=sum(vn),**dict(zip(cols,x))))
        identical(np.sort(np.concatenate(tested)),np.flatnonzero(ok&(d.fold_id>0)))
    assert Counter(hashes)=={'<i8':792}
    df=pd.DataFrame(output)
    df.to_csv(ROOT/'splits_verified.csv',index=False)
    d.report['split_checks']=dict(total=len(df),no_electrode_or_well_overlap=True,
                    fixed_npz_train_and_test_exact=int((df.population=='fixed').sum()),
                    disjoint_test_union_all_eligible_cross=True,complete_inner_coverage=True,
                    eligible_validation_groups=int(df.inner_groups.sum()),inner_labels_scored=int(df.validated.sum()),
                    minfit=int(df.minfit.min()),minval=int(df.minval.min()),hash_formats=dict(Counter(hashes)))
    print(json.dumps(d.report,indent=2))
    (ROOT/'geometry_report.json').write_text(json.dumps(d.report,indent=2),encoding='utf-8')
if __name__=='__main__': compare(Design())
