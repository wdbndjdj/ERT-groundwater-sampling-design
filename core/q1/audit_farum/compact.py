"""Write three small archive tables directly from the independent estimates."""
from pathlib import Path
import argparse
from readback import HERE, records, save, verify

LABELS = {'F1':('L1D1','L2D1','L2D2'),'F2':('L2D2','L1D2','L1D1')}


def export(tables,nested,out):
    out.mkdir(parents=True,exist_ok=True)
    main = records(tables/'pair_scores.csv')
    chosen = records(nested/'pair_scores.csv')
    offsets = records(nested/'choices.csv')
    short, folds = [], []
    for event,(actual,horizontal,swapped) in LABELS.items():
        def field_rows(name,measurement):
            src = chosen if name in ('F','M') else main
            return {r['pair']:float(r[measurement]) for r in src if r.get('case','primary')=='primary'
                    and r['event']==event and r['model']==name}
        origin = field_rows(actual,'mdae')
        info = {r['pair']:r for r in offsets if r['event']==event}
        verify(len(origin)==6 and set(origin)==set(info),'Inconsistent held-out pairs')
        columns = dict(B='B',K=actual,H=horizontal,S=swapped,F='F',M='M')
        for metric in ('mdae','mae','p90'):
            series = {name:field_rows(key,metric) for name,key in columns.items()}
            verify(all(set(s)==set(origin) for s in series.values()), 'Incomplete scores')
            av = {name:sum(s.values())/len(s) for name,s in series.items()}
            scores = dict(event=event,metric=metric,pairs=len(origin),
                          n_scored=sum(int(m['test_n']) for m in info.values()),**av)
            scores.update({name+'_minus_K':value-av['K'] for name,value in av.items() if name!='K'})
            short.append(scores)
            if metric=='mdae':
                for pair in sorted(origin):
                    item = info[pair]
                    vals = {name:s[pair] for name,s in series.items()}
                    folds.append(dict(event=event,pair=pair,n_train=item['training_n'],
                              n_scored=item['test_n'],**vals,
                              K_amplitude=field_rows(actual,'amplitude')[pair],
                              selected_dx_m=item['dx'],selected_dy_m=item['dy'],inner_gap=item['gap']))
    save(out/'Table_Farum.csv',short)
    save(out/'Table_Farum_pairs.csv',folds)
    rows = records(tables/'contrasts.csv')
    audit = []
    for r in rows:
        if r['constraint']!='free' and (r['case']!='primary' or r['event']=='pre'):
            continue
        audit.append({k:r[k] for k in ('case','event','constraint','pairs','cross_keys','B','L1D1',
                      'L1D2','L2D1','L2D2','horizontal_advantage','full_swap_advantage',
                      'B_minus_recorded','wins_horizontal','wins_full_swap','wins_B','positive_recorded')})
    save(out/'Table_Farum_checks.csv',audit)


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--tables',type=Path,default=HERE/'tables')
    ap.add_argument('--nested',type=Path,default=HERE/'nested')
    ap.add_argument('--out',type=Path,default=HERE/'compact')
    args=ap.parse_args()
    export(args.tables,args.nested,args.out)
