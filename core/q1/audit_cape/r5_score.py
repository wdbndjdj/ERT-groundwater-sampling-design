"""Score fully frozen predictions, never choose models from test errors."""
import json
import numpy as np
import pandas as pd
from geometry_check import SAVED,G,identical
from r5_layout import OUT,restriction
from nested_check import orbit_rank,weights
from outer_check import COLUMNS,error_metrics

ORDER=['primary','score_only','R5']
MODELS=['B','K','F','M']
PHS=['pre','near','passage','late']
MIRROR=['D','MAE_I','MAE_P','MAE_mid','MdAE_I','MdAE_P','MdAE_mid','advantage','mid_advantage']

def baseline(z,k):
    orbits,_=orbit_rank(z['inner'],k)
    P=z['grid_pred']
    return np.column_stack((z['B'],z['K'],P@weights(orbits,1),P@weights(orbits,10),z['pump'])),orbits[0]
def physical(pred,obs):
    i,p=pred[:,1],pred[:,4]
    ei=abs(i-obs);ep=abs(p-obs);em=abs(.5*(i+p)-obs)
    D=.5*np.mean(abs(i-p));advantage=ep.mean()-ei.mean()
    assert abs(advantage)<=2*D+1e-12
    return dict(D=D,MAE_I=ei.mean(),MAE_P=ep.mean(),MAE_mid=em.mean(),
            MdAE_I=np.median(ei),MdAE_P=np.median(ep),MdAE_mid=np.median(em),
            advantage=advantage,mid_advantage=em.mean()-ei.mean(),
            agreement=advantage/(2*D) if D else np.nan)
def to_groups(survey,cols,with_model):
    dates=[];phases=[];axis=['support','phase']+(['model'] if with_model else [])
    for series,tmp in [('main',survey.loc[survey.flag==0]),('include_flags',survey)]:
        days=tmp.groupby(axis+['day'],sort=False,as_index=False)[cols].mean()
        days['series']=series
        group=days.groupby(axis,sort=False)[cols].mean()
        group['ndates']=days.groupby(axis,sort=False).size()
        group['n_files']=tmp.groupby(axis,sort=False).size()
        group['series']=series
        if not with_model:
            group['n_I_better']=tmp.groupby(axis,sort=False).advantage.apply(lambda x:int((x>0).sum()))
        dates.append(days);phases.append(group.reset_index())
    return pd.concat(dates,ignore_index=True),pd.concat(phases,ignore_index=True)
def normalized(frame,keys):
    frame=frame.copy()
    m=frame.pivot(index=keys,columns='model',values='mdae')
    for k in ['B','F']:
        x=m[k].reindex(pd.MultiIndex.from_frame(frame[keys])).to_numpy()
        frame['delta_'+k]=x-frame.mdae
        frame['gain_'+k+'_pct']=100*(1-frame.mdae/x)
    frame['over_F_in_B_points']=100*frame.delta_F/(frame.delta_B+frame.mdae)
    return frame
def check(frame,orig,keys,cols):
    a=frame[frame.support=='primary'].set_index(keys).sort_index()
    b=orig.set_index(keys).sort_index()
    assert a.index.equals(b.index)
    diff=abs(a[cols]-b[cols]).max().max()
    assert diff<1.e-9
    return float(diff)
def run():
    d,shared,_=restriction()
    summary=[];mirror=[];choices=[];fit_count=0
    for name,(day,phase,flag) in d.meta.items():
        for k in range(1,7):
            old_tr,old_te,_=d.split(name,k)
            new_tr,new_te,inner=d.split(name,k,'R5')
            assert not np.setdiff1d(new_tr,old_tr).size and not np.setdiff1d(new_te,old_te).size
            with np.load(SAVED/f'{name}_f{k}.npz') as z:
                identical(old_tr,z['tr']); identical(old_te,z['te'])
                full,orig_group=baseline(z,k)
            pick=np.searchsorted(old_te,new_te)
            identical(old_te[pick],new_te)
            with np.load(OUT/'fits'/f'{name}_f{k}.npz') as z:
                identical(new_tr,z['tr']);identical(new_te,z['te'])
                filt=z['pred']
                assert int(z['groups'])==len(inner) and z['maxrel']<1e-8 and np.isfinite(filt).all()
                orbit=np.flatnonzero(z['fw']>0)
                choices.append(dict(survey=name,day=day,phase=phase,flag=flag,fold=k,primary_first=min(orig_group),
                          primary_last=max(orig_group),R5_first=orbit[0],R5_last=orbit[-1],
                          changed=int(tuple(orbit)!=tuple(orig_group)),R5_M_slots=int(np.count_nonzero(z['mw']))))
                fit_count+=117*len(inner)
            for label,tr,te,pred in [('primary',old_tr,old_te,full),('score_only',old_tr,new_te,full[pick]),
                              ('R5',new_tr,new_te,filt)]:
                obs=d.y[name][te]
                assert len(obs)==len(pred) and np.isfinite(obs).all()
                ids=dict(support=label,survey=name,day=day,phase=phase,flag=flag,fold=k,n_train=len(tr),n=len(te))
                for j,m in enumerate(MODELS):
                    summary.append(dict(**ids,model=m,**error_metrics(obs,pred[:,j])))
                if k==1:mirror.append(dict(**ids,**physical(pred,obs)))
    assert fit_count==1570023
    folds=pd.DataFrame(summary); physicals=pd.DataFrame(mirror); selection=pd.DataFrame(choices)
    survey_keys=['support','survey','phase','day','flag']
    surveys=folds.groupby(survey_keys+['model'],sort=False,as_index=False)[COLUMNS].mean()
    dates,phases=to_groups(surveys,COLUMNS,True)
    mirror_dates,mirror_phases=to_groups(physicals,MIRROR,False)
    for tbl in [mirror_dates,mirror_phases]:
        tbl['agreement']=tbl.advantage/(2*tbl.D)
        assert tbl.agreement.abs().max()<=1+1e-12
    filters={'folds':(folds,survey_keys+['fold']),'surveys':(surveys,survey_keys),
             'dates':(dates,['support','series','phase','day']),'phases':(phases,['support','series','phase'])}
    diffs={}
    base=G/'orbits'/SAVED.name
    for file,(frame,keys) in filters.items():
        ref=pd.read_csv(base/(file+'.csv'));ref=ref[ref.model.isin(MODELS)]
        normalized_frame=normalized(frame,keys)
        diffs[file]=check(normalized_frame,ref,[k for k in keys if k!='support']+['model'],COLUMNS)
        normalized_frame.to_csv(OUT/(file+'.csv'),index=False)
    for f,table in [('mirror',physicals),('mirror_dates',mirror_dates),('mirror_phases',mirror_phases),('choices',selection)]:
        table.to_csv(OUT/(f+'.csv'),index=False)
    ref=pd.read_csv(base/'mirror_by_phase.csv').query('predictor=="primary"')
    diffs['mirror_phases']=check(mirror_phases.query('series=="main"'),ref,['phase'],MIRROR+['agreement','n_I_better'])
    rows=[]
    for series in ['main','include_flags']:
        for phase in PHS:
            risks=phases.loc[(phases.series==series)&(phases.phase==phase)].pivot(index='support',columns='model',values='mdae')
            mir=mirror_phases.loc[(mirror_phases.series==series)&(mirror_phases.phase==phase)].set_index('support')
            for label in ORDER:
                r=risks.loc[label];t=mir.loc[label]
                rows.append(dict(series=series,phase=phase,support=label,ndates=t.ndates,n_files=t.n_files,
                    **r[MODELS].to_dict(),K_over_B_pct=100*(1-r.K/r.B),K_over_F_pct=100*(1-r.K/r.F),F_minus_K=r.F-r.K,
                    D=t.D,MAE_I=t.MAE_I,MAE_P=t.MAE_P,MAE_mid=t.MAE_mid,advantage=t.advantage,
                    agreement=t.agreement,n_I_better=int(t.n_I_better)))
    table=pd.DataFrame(rows)
    table.to_csv(OUT/'comparison.csv',index=False)
    effects=[]
    for (series,phase),items in table.groupby(['series','phase'],sort=False):
        q=items.set_index('support')
        for m in MODELS+['F_minus_K','K_over_B_pct','K_over_F_pct','D','MAE_I','MAE_P','MAE_mid','advantage','agreement']:
            b,mid,h=q.loc[ORDER,m]
            effects.append(dict(series=series,phase=phase,metric=m,total=h-b,scoring_set=mid-b,refit_and_reselection=h-mid))
    pd.DataFrame(effects).to_csv(OUT/'decomposition.csv',index=False)
    report=dict(total_folds=len(folds),physical_records=len(physicals),primary_recovered=diffs,inner_candidate_fits=fit_count,
             test_support_nested=True,changed_orbits_all=int(selection.changed.sum()),
             changed_orbits_primary_monitor=int(selection.query('flag==0 and day>=0').changed.sum()),
             total_primary_monitor=int(len(selection.query('flag==0 and day>=0'))))
    (OUT/'score_checks.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(table.query('series=="main"').round(5).to_string(index=False));print(json.dumps(report,indent=2))
if __name__=='__main__':run()
