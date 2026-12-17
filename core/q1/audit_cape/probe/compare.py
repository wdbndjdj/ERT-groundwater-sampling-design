"""Compare independent replay to the original files, without importing original code."""
from pathlib import Path
from hashlib import sha256
import json
import pandas as pd
import numpy as np
HERE=Path(__file__).resolve().parent
FIELD=HERE.parents[1]/'decision'/'field'

def compare(file,keys):
    ref=pd.read_csv(FIELD/(file+'.csv'))
    local_name='main_geometry' if file=='geometry' else file
    local=pd.read_csv(HERE/(local_name+'.csv'))
    local=local.loc[(local.variant!='R5')&(local.design!='band')]
    a,b=[t.set_index(keys).sort_index() for t in [ref,local]]
    assert a.index.is_unique and b.index.is_unique and a.index.equals(b.index)
    errors={}
    for c in a:
        if (file in ['dates','phases','equal_groups'] and c.startswith('select_')) or c in ('first_gap','mean_gap','sensitivity','delta') or file in ['scores','dates','phases','equal_groups'] and (
                   c.startswith('MAE') or c in ['D','E','perfect_end','mid_minus_best','mid_minus_rule','I_minus_rule','B_minus_rule','oracle_gap','adv_I']):
            assert np.isfinite(b[c]).all() and np.isfinite(a[c]).all()
            errors[c]=float(abs(a[c]-b[c]).max())
        else:
            assert (a[c]==b[c]).all(),(file,c,a.loc[a[c]!=b[c],c].head(),b.loc[a[c]!=b[c],c].head())
    return dict(rows=len(b),exact_other_columns=True,max_errors=errors)
def inspect():
    keys=['variant','survey','direction']
    group=['variant','design','budget','rule']
    reports={}
    assert sha256((HERE/'DESIGN.md').read_bytes()).hexdigest()==(HERE/'DESIGN.sha256').read_text().split()[0]
    for file,idx in [('splits',keys),('geometry',keys+['rank']),('decisions',keys+['budget','rule']),
                       ('scores',keys+['budget','rule']),('dates',group+['phase','day']),
                       ('phases',group+['phase']),('equal_groups',group)]:
        reports[file]=compare(file,idx)
        print(file,reports[file]['rows'],max(reports[file]['max_errors'].values(),default=0))
    assert max(x for r in reports.values() for x in r['max_errors'].values())<1e-6
    (HERE/'matches.json').write_text(json.dumps(reports,indent=2),encoding='utf-8')
if __name__=='__main__':inspect()
