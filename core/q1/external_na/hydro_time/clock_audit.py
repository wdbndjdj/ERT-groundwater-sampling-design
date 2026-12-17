"""Audit original workbook timing expressions and date labels, without ERT scores."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from datetime import datetime,timedelta
from pathlib import Path
from zipfile import ZipFile
from statistics import median
import json,re,struct,sys
from water_days import P,stamp,write,digest
from attach_dates import files
SRC=P.parent
sys.path.insert(0,str(SRC))
from biff8_read import workbook_bytes,records,strings,sheets,u16,u32,f64,worksheet
from fetch_cape import checked_read

def ranges(raw):
    body=checked_read(raw/'MLSdata2002.xls')
    wb=workbook_bytes(body)
    tabs=sheets(wb);assert [s for s,o in tabs]==['MLSchart','E,F,outlet','data']
    assert all(a.encode('utf-16-le') in body for a in ['Time, in Days','SpC, in uS/cm','Well E','Well F','Outlet'])
    shared=defaultdict(list);proof={};formula={};const=[]
    # In the fixed BIFF8 stream relative references point to the same row,
    # with column offsets -4,-3,-2,-1. Integers use 0x1e and a 16-bit number.
    # The two-byte 0xe8 0x02 literal encodes 744 = 31 x 24 for July -> August.
    h=bytes.fromhex('4c0000fcc01e070004151ee80215054c0000fdc01e100004151e18001505034c0000fec01e08000415034c0000ffc01e080004151e3c00061503')
    d=bytes.fromhex('4c0000ffc01e180006')
    for k,v in records(wb,tabs[-1][1]):
        if k==0x4bc:
            a,b,first,last,unused,n,sz=struct.unpack_from('<HHBBBBH',v)
            assert first==last and first in (4,5) and n==b-a+1 and len(v)==10+sz
            assert v[10:]==(h if first==4 else d)
            label=chr(65+first);shared[label].append([a+1,b+1])
            for row in range(a,b+1):
                assert (row,first) not in proof;proof[row,first]=(a,first)
        elif k==6:
            r,c=u16(v),u16(v,2)
            if (r,c)==(0,6):continue
            assert c in [4,5] and 11<=r<=232
            formula[r,c]=v[22:]
        elif k==0xbd and u16(v)==10:const.append((u16(v,2),u16(v,len(v)-2)))
    for (r,c),tokens in formula.items():
        if (r,c)==(103,5):assert tokens==bytes.fromhex('44670004c01e180006')
        else:assert tokens==b'\x01'+struct.pack('<HH',*proof[r,c])
    assert len(formula)==444 and len(proof)==443
    assert (10,5) not in formula and (5,23) in const
    t=worksheet(body,2)
    assert t[1][:6]==['MO','DY','HR','MIN','HOURS','DAYS'] and t[1][21:]==['OUTLET','E','F','SAMPLES?']
    assert len(t)==233 and t[10][4] is None and t[10][5]==0
    ts=[];origins=[];ids=[];times=defaultdict(list)
    for r in t[2:]:
        m,day,hh,mm=map(int,r[:4]);clock=datetime(2002,m,day,hh,mm)
        ts.append(clock);x,y=r[4:6]
        if x is not None:
            calc=(m-7)*744+(day-16)*24+(hh-8)+(mm-8)/60
            assert m in (7,8) and abs(x-calc)<1e-10 and abs(y-calc/24)<1e-10
            origins.append(clock-timedelta(hours=x))
        if r[24]:ids.append((clock,int(r[24].removeprefix('Y-'))))
        for k,j in [('centre_16.43',12),('outlet',21),('well_E',22),('well_F',23)]:
            if r[j] not in [None,'NaN']:times[k].append(clock)
        if all(a not in [None,'NaN'] for a in r[6:21]):times['complete_15'].append(clock)
    assert len(set(origins))==1 and len(origins)==222
    assert len(ids)==32 and sorted(n for t,n in ids)==list(range(1,33))
    zero=origins[0];finish=zero+timedelta(hours=9)
    def neighbors(anchor):
        return dict(last_before=stamp(max(t for t in ts if t<anchor)),first_after=stamp(min(t for t in ts if t>anchor)))
    interval={k:dict(n=len(v),first=stamp(v[0]),last=stamp(v[-1]),pre=sum(t<zero for t in v)) for k,v in times.items()}
    return dict(input_sha256=digest(raw/'MLSdata2002.xls'),sheets=[s for s,o in tabs],
                hours_formula='(MO-7)*744+(DY-16)*24+(HR-8)+(MIN-8)/60',days_formula='HOURS/24',
                shared_formula_ranges_excel=dict(shared),explicit_days_formula_cell='F104',cached_time_pairs=len(origins),
                clock_origin=stamp(zero),nominal_end_plus9h=stamp(finish),origin_adjacent_water_samples=neighbors(zero),
                end_adjacent_water_samples=neighbors(finish),calendar_rows=len(ts),calendar_first=stamp(ts[0]),calendar_last=stamp(ts[-1]),
                sparse_labels=len(ids),decreasing_label_pairs=[[n,b] for (_,n),(_,b) in zip(ids,ids[1:]) if n>b],
                row11=dict(stamp=stamp(ts[8]),hours=t[10][4],days=t[10][5],days_formula=False,relative_min=(ts[8]-zero).total_seconds()/60),
                channel_windows=interval)
def ert(raw,out):
    # This part reads only workbook directories, formula metadata, textual
    # labels and dimensions. Numeric resistance cells are not decoded.
    checked_read(raw/'ER_data_files.zip')
    meta={m:(sid,a,b) for sid,a,b,m in files(raw)}
    table=[];dims=Counter();stamps=Counter();texts=[];form=Counter()
    with ZipFile(raw/'ER_data_files.zip') as z:
        for key in sorted(list(meta)+['ER_data_files/alldata.xls']):
            t=z.getinfo(key);stamps[t.date_time[0]]+=1;wb=workbook_bytes(z.read(key))
            ss=strings(wb);texts+=ss;header=''
            for i,(sheet,pos) in enumerate(sheets(wb)):
                for k,v in records(wb,pos):
                    if k==0x200:dims[(u32(v,4),u16(v,10))]+=1
                    if k==6:form[(u16(v),u16(v,2),v[22:].hex())]+=1
                    if k==0xfd and u16(v)==0 and u16(v,2)==1:
                        assert i==0 and not header;header=ss[u32(v,6)]
            if key not in meta:continue
            sid,a,b=meta[key];label='';prev='';nxt=''
            if header:
                day,hh,mm=re.fullmatch(r'\s*\(\s*(\d+)\s+July\s+(\d{2})(\d{2})(?:\s+AC)?\s*\)\s*',header).groups()
                h=datetime(2002,7,int(day),int(hh),int(mm));assert a==b==h.date().isoformat()
                label=stamp(h);prev=stamp(h-timedelta(hours=6));nxt=stamp(h+timedelta(hours=6))
            table.append(dict(survey_id=sid,date_from=a,date_to=b,header_clock=label,AC=bool('AC' in header),
                              if_end_start_minus_6h=prev,if_start_end_plus_6h=nxt))
    assert dims==Counter({(0,0):54,(7201,10):34,(7201,31):1})
    assert form==Counter({(0,0,'1eb0041e060005'):27})
    assert len(texts)==16 and sum(bool(r['header_clock']) for r in table)==15
    assert len(table)==34 and sum(r['AC'] for r in table)==3
    known=defaultdict(list)
    for r in table:
        if r['header_clock']:known[r['date_from']].append(datetime.fromisoformat(r['header_clock']))
    gaps=[(b-a).total_seconds()/60 for g in known.values() for a,b in zip(sorted(g),sorted(g)[1:])]
    write(out/'ert_header_scenarios.csv',sorted(table,key=lambda x:x['survey_id']))
    return dict(input_sha256=digest(raw/'ER_data_files.zip'),workbooks=sum(stamps.values()),zip_modified_year_counts=dict(stamps),
                nonempty_individual_sheets=dims[7201,10],composite_sheets=dims[7201,31],empty_sheets=dims[0,0],
                formulas_only_A1_count=sum(form.values()),text_labels=len(texts),n_B1=15,n_AC=3,
                first_B1=min(r['header_clock'] for r in table if r['header_clock']),last_B1=max(r['header_clock'] for r in table),
                dates_with_B1=len(known),within_date_label_gaps_min=sorted(gaps),median_gap_min=median(gaps))
if __name__=='__main__':
    p=ArgumentParser(description=__doc__);p.add_argument('--raw',type=Path,default=SRC/'raw')
    p.add_argument('--output',type=Path,default=P);a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True)
    report=dict(water=ranges(a.raw),electrical_metadata=ert(a.raw,a.output))
    (a.output/'clock_report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2))
