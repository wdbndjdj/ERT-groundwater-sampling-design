"""Foster & Singha physical tank input reader; do not execute any third-party code.

The upstream CC BY-NC workbooks are read in memory, including cached cell values
used as cross-checks. Vp/In, not the instrument apparent-resistivity column, is R.
"""
from __future__ import annotations
import csv, hashlib, io, json, math, re, struct, sys, zlib
from collections import Counter
from datetime import datetime, timedelta
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parent
RAW=ROOT/'tank'
DATA=RAW/'3D_tank_well_and_electrode_locations.zip'
SHA256='896feb30a70c912985d317211f7ae4054adc2bf0143fe0ad0f078dbdbe79a554'
ANCHOR=datetime(2019,3,20,10,15)
EXCEL=datetime(1899,12,30)
DAY0=(ANCHOR-EXCEL).total_seconds()/86400
def ensure(condition,*detail):
    if not condition:raise ValueError(detail)

def sheet_blob(name):
    with ZipFile(DATA) as z:
        files=[n for n in z.namelist() if n.endswith('.xlsx') and name in n]
        ensure(len(files)==1,name,files)
        return io.BytesIO(z.read(files[0]))

def simple(name,tab=None):
    # Only for small native data workbooks. The million-row padded sheet is streamed below.
    import openpyxl
    with sheet_blob(name) as data:
        b=openpyxl.load_workbook(data,data_only=True,read_only=True,keep_links=False)
        try:return list((b[tab] if tab else b.active).values)
        finally:b.close()

def verify():
    with DATA.open('rb') as f: ensure(hashlib.file_digest(f,'sha256').hexdigest()==SHA256,'digest')
    meta=json.loads((RAW/'metadata.json').read_text(encoding='utf-8'))
    row=next(r for r in meta['files'] if r['file_name']==DATA.name)
    with DATA.open('rb') as f:ensure(hashlib.file_digest(f,'md5').hexdigest()==row['checksum'],'provider md5')

def sheet_rows(f):
    """Feed literal row elements of this pinned Excel file, retaining row identifiers.
    Reject an incompatible XML layout rather than silently substituting column positions.
    """
    prev=0; pending=b''
    while chunk:=f.read(1<<20):
        pieces=(pending+chunk).split(b'</row>');pending=pieces.pop()
        if prev==0:pieces[0]=pieces[0].split(b'<sheetData>',1)[-1]
        for item in pieces:
            ensure(item.startswith(b'<row r="'),item[:90])
            i=int(item[8:item.find(b'"',8)])
            ensure(i>prev,i,prev);prev=i
            yield i,item
    ensure(b'</sheetData>' in pending and b'<row ' not in pending,'trailing data')

def ert(name='Experiment_3_Electrical_Resistivity',profile=None):
    # Filter spreadsheet formatting tails, not observations; all retained data rows carry A and K/L.
    pat=re.compile(br'<c r="([A-Z]+)(\d+)"[^>]*?(?:/>|>(?:<f[^>]*(?:/>|>[^<]*</f>))?<v>([^<]*)</v></c>)')
    with sheet_blob(name) as b, ZipFile(b) as zz:
        ss=[''.join(s.itertext()) for s in ET.fromstring(zz.read('xl/sharedStrings.xml'))]
        with zz.open('xl/worksheets/sheet1.xml') as f:
            for i,item in sheet_rows(f):
                if b'<v>' not in item:
                    if profile is not None:profile['no_values']+=1
                    continue
                vals={col:v for col,n,v in pat.findall(item) if v and int(n)==i}
                if i==1:
                    for c,label in {b'A':'Electrode configuration',b'K':'Vp',b'L':'In',b'Z':'Date',b'AC':'Resistance (ohms)'}.items():
                        ensure(ss[int(vals[c])].strip()==label,c,label)
                    continue
                if b'K' not in vals and b'L' not in vals:
                    if profile is not None:profile['empty_KL']+=1
                    ensure(b' t="s"><v>26' not in item,'row has instrument header but no K,L',i)
                    continue
                ensure(all(x in vals for x in (b'A',b'K',b'L',b'Z')),i,vals)
                if profile is not None:profile['instrument_rows']+=1
                yield i,vals

def diagnose():
    verify()
    from collections import defaultdict
    for name in ('Experiment_3_Background','Experiment_3_Electrical_Resistivity'):
        profile=Counter();cols=Counter(); ids=Counter(); prevseq=0;prevtime=None; jumps=[];breaks=[]; examples=[];errors=0
        for i,v in ert(name,profile):
            a=int(v[b'A']);ids[a]+=1; cols.update(v.keys())
            t=EXCEL+timedelta(seconds=round(float(v[b'Z'])*86400))
            if a!=prevseq%165+1:breaks.append((i,a,prevseq))
            if prevtime and not 0<=(t-prevtime).total_seconds()<120:jumps.append((i,a,prevtime.isoformat(),t.isoformat()))
            if i in (2,16336,16337,16414,16415,16416):examples.append((i,a,t.isoformat(),v.get(b'AB')))
            if float(v[b'L'])==0:errors+=1
            prevseq=a;prevtime=t
        print(name,profile,len(ids),ids.most_common(2),ids.most_common()[-2:],i,prevtime,errors)
        print('row issues',len(breaks),breaks[:5],'time jumps',len(jumps),jumps[:12])
        print('examples',examples,'cols',cols,flush=True)
if __name__=='__main__':diagnose()
