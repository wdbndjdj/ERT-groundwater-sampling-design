"""All primary outer splits: refit all 117 translations, moving location, no-local
and two no-nuisance controls, scoring both archived and symmetry-corrected rules."""
import json,time
import numpy as np
import pandas as pd
from geometry_check import Design,ROOT,SAVED,identical
from irls import Refit,GRID,NONE,KNOWN,direct_check
from nested_check import orbit_rank,weights

COLUMNS=['mdae','mae','p90','rmse','bias']
ARCHIVED=['B','K','F','M','pump','centre','flow','raw_B','raw_K','F_equal']
def error_metrics(obs,pred):
    r=pred-obs; a=abs(r)
    return dict(mdae=np.median(a),mae=np.mean(a),p90=np.quantile(a,.90),rmse=np.sqrt(r@r/len(r)),
                bias=np.median(r),hit=np.mean(np.sign(obs)==np.sign(pred)))

def compare_frame(frame,basename,keys,cols=COLUMNS):
    target=pd.read_csv(SAVED/(basename+'.csv')).set_index(keys).sort_index()
    local=frame[frame.model.isin(ARCHIVED)].set_index(keys).sort_index()
    assert (local.index==target.index).all()
    return {k:float(abs(local[k]-target[k]).max()) for k in cols}

def group(df,keys):
    return df.groupby(keys,as_index=False,sort=False)[COLUMNS].mean()

def summarize(df):
    survey=group(df,['survey','day','phase','flag','model'])
    dates=[]
    for series,slice_ in [('main',survey.loc[survey.flag==0]),('include_flags',survey)]:
        date=group(slice_,['day','phase','model'])
        date['series']=series; dates.append(date)
    dates=pd.concat(dates,ignore_index=True)
    phases=group(dates,['series','phase','model'])
    for name,frame,keys in [('surveys',survey,['survey','day','phase','flag']),('dates',dates,['series','day','phase']),
                              ('phases',phases,['series','phase'])]:
        for model in ['B','F','F_orbit']:
            risk=frame[frame.model==model].set_index(keys).mdae
            ref=risk.reindex(pd.MultiIndex.from_frame(frame[keys])).to_numpy()
            frame['gain_'+model+'_pct']=100*(1-frame.mdae/ref)
            frame['delta_'+model]=ref-frame.mdae
            if model=='B':b=ref
            if model=='F':frame['over_F_in_B_points']=100*(ref-frame.mdae)/b
        frame.to_csv(ROOT/('check_'+name+'.csv'),index=False)
    results={'folds':compare_frame(df,'folds',['survey','day','phase','flag','fold','model'],COLUMNS+['hit'])}
    for name,frame,keys in [('surveys',survey,['survey','day','phase','flag']),('dates',dates,['series','day','phase']),
                              ('phases',phases,['series','phase'])]:
        results[name]=compare_frame(frame,name,keys+['model'],COLUMNS+['gain_B_pct','gain_F_pct','over_F_in_B_points','delta_B','delta_F'])
    return results

def check():
    d=Design()
    locs=[(min(12.,2.+1.9*r),5.) for r in range(7)]
    fit=Refit(d,locs)
    all_rows=[]; stats=[]
    start=time.perf_counter()
    for s,(day,phase,flag) in d.meta.items():
        move=NONE+1+min(max(0,day),6)
        for k in range(1,7):
            tr,te,inner=d.split(s,k)
            y=d.y[s]
            pred,beta,it,stat=fit.run(tr,te,[*range(117),NONE,move],y[tr])
            controls,_,cit,cstat=fit.run(tr,te,[NONE,KNOWN],y[tr],aux=False)
            check_grid=pred[:,:117]
            with np.load(SAVED/f'{s}_f{k}.npz') as z:
                ranks=z['ranking']; scores=z['inner']
                identical(np.argsort(scores,kind='stable'),ranks)
                i=int(ranks[0]); equal=int(np.argmin(z['inner_equal']))
                groups,smoothed=orbit_rank(scores,k)
                fw=weights(groups,1); mw=weights(groups,10)
                assert i in groups[0]
                low=min(groups[0]); high=max(groups[0])
                models={'B':pred[:,117],'K':pred[:,KNOWN],'F':pred[:,i],'M':pred[:,ranks[:10]].mean(1),
                        'flow':pred[:,118],'raw_B':controls[:,0],'raw_K':controls[:,1],
                        'F_equal':pred[:,equal],'pump':pred[:,GRID.index((12,5))],'centre':pred[:,GRID.index((7,5))]}
                deltas={m:float(abs(models[m]-z[m]).max()) for m in ARCHIVED}
                stats.append(dict(survey=s,fold=k,D_Grid_pred=float(abs(check_grid-z['grid_pred']).max()),
                            D_Grid_coef=float(abs(beta[:117].T-z['grid_coef']).max()),
                            D_fixed_coef=float(abs(beta[[NONE,KNOWN,GRID.index((12,5)),GRID.index((7,5)),118]].T-z['physical']).max()),
                            maxit=int(max(it.max(),cit.max())),max_relative_grad=float(max(stat.max(),cstat.max())),
                            F_archived=i,F_low=low,F_high=high,M_nonzero=int(np.count_nonzero(mw)),**deltas))
                models.update(F_orbit=check_grid@fw,M_orbit=check_grid@mw,F_low=pred[:,low],F_high=pred[:,high])
            for m,item in models.items():
                all_rows.append(dict(survey=s,day=day,phase=phase,flag=flag,fold=k,model=m,n_train=len(tr),
                                     n=len(te),**error_metrics(y[te],item)))
        print(s,round(time.perf_counter()-start,1),max(stats[-1][m] for m in ARCHIVED),flush=True)
    frame=pd.DataFrame(all_rows); frame.to_csv(ROOT/'check_folds.csv',index=False)
    deltas=pd.DataFrame(stats); deltas.to_csv(ROOT/'outer_deltas.csv',index=False)
    assert len(deltas)==198
    report=dict(splits=len(deltas),new_irls_fits=len(deltas)*121,all_117_fits_per_split=True,
                farthest_1d_quadrature_disagreement=direct_check(),
                max_relative_grad=float(deltas.max_relative_grad.max()),maxit=int(deltas.maxit.max()),
                max_discrepancies={m:float(deltas[m].max()) for m in ARCHIVED+['D_Grid_pred','D_Grid_coef','D_fixed_coef']},
                max_scores=summarize(frame))
    print(json.dumps(report,indent=2))
    (ROOT/'outer_report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    assert max(report['max_discrepancies'].values())<1e-5
    assert max(m for row in report['max_scores'].values() for m in row.values())<1e-5
if __name__=='__main__':check()
