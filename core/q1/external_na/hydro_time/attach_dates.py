"""Add survey filename labels to previously computed water groups; no ZIP bodies read."""
from argparse import ArgumentParser
from pathlib import Path
from datetime import date
from collections import defaultdict,Counter
from zipfile import ZipFile
import json,re
from water_days import P,write,table,digest

def files(raw):
    with ZipFile(raw/'ER_data_files.zip') as z:
        names=[x for x in z.namelist() if x.startswith('ER_data_files/') and x.endswith('.xls') and not x.endswith('/alldata.xls')]
    assert len(names)==34
    for name in names:
        fn=name.split('/')[-1]
        if fn.startswith('background'):
            left,right=re.fullmatch(r'background(\d{4})-(\d{4})\.xls',fn).groups()
            def iso(s):return date(2002,int(s[:2]),int(s[2:])).isoformat()
            yield 'bg'+left+'_'+right,iso(left),iso(right),name
        else:
            day,month,index=re.fullmatch(r'3Dbatch_(\d+)(July|Aug)_(\d+)\.xls',fn).groups()
            when=date(2002,7 if month=='July' else 8,int(day))
            yield when.strftime('t%m%d_')+index,when.isoformat(),when.isoformat(),name

def join(raw,out):
    ledger=json.loads((out/'water_only.json').read_text())
    assert ledger['output_sha256']['water_days.csv']==digest(out/'water_days.csv')
    days=table(out/'water_days.csv')
    daily={r['date']:r for r in days if r['stage']=='post'}
    zero=ledger['origin'][:10]
    pool=defaultdict(list);records=[]
    for sid,a,b,name in sorted(files(raw)):
        r=dict(survey_id=sid,date_from=a,date_to=b,survey_filename=name)
        status='date_range' if a!=b else 'origin_date' if a==zero else 'same_date_only'
        r['scope']=status
        if a==b:pool[a].append(sid)
        for key in ('CO_main','AO_main','CO_median9','AO_median9','CO_samples9','AO_samples9'):
            r[key]=daily[a][key] if status=='same_date_only' else 'NA'
        records.append(r)
    write(out/'filename_labels.csv',records)
    bydate=[]
    for d in sorted(pool):
        x=daily[d]
        r=dict(date=d,day=(date.fromisoformat(d)-date.fromisoformat(zero)).days,files=len(pool[d]),ids=';'.join(pool[d]))
        r.update({k:x[k] for k in ['C_n','A_n','O_n','C_median','A_median','O_median','C_delta','A_delta','O_delta']})
        for k in ('CO_main','AO_main','CO_median9','AO_median9','CO_samples9','AO_samples9'):
            r[k]=x[k] if d!=zero else 'NA'
        bydate.append(r)
    assert len(bydate)==15 and len(records)==34 and len(set(r['survey_id'] for r in records))==34
    assert sum(r['files'] for r in bydate)==32
    write(out/'monitor_dates.csv',bydate)
    summary={'source':'ZIP member names only, no worksheet values','n_files':len(records),'n_monitor_dates':len(bydate),
             'n_monitor_files':sum(r['files'] for r in bydate),'n_background_files':sum(r['scope']=='date_range' for r in records),
             'counts_dates':{},'counts_files':{}}
    for k in ('CO_main','AO_main','CO_median9','AO_median9','CO_samples9','AO_samples9'):
        summary['counts_dates'][k]=Counter(r[k] for r in bydate)
        summary['counts_files'][k]=Counter(r[k] for r in records if r['date_from']==r['date_to'])
    (out/'filename_join.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':
    p=ArgumentParser(description=__doc__);p.add_argument('--raw',type=Path,default=P.parent/'raw')
    p.add_argument('--output',type=Path,default=P);a=p.parse_args();join(a.raw,a.output)
