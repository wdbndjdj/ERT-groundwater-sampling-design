"""Narrow, read-only calendar & port reader for the checksummed July 2002 workbook.
No external packages, ERT data, generated observation tables or parent code.
Source: Singha (2019), HydroShare 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1
(CC BY-NC 4.0). New extraction and reanalysis; original measurements not bundled.
"""
from pathlib import Path
from hashlib import sha256
from struct import unpack_from,iter_unpack,pack,unpack
from datetime import datetime,date,timedelta
from collections import defaultdict,Counter
from fractions import Fraction as F
import math
P=Path(__file__).resolve().parent
PROT=P.parents[1]/'protocols'
BOOK=P.parents[1]/'external_na'/'raw'/'MLSdata2002.xls'
PIN='5eda3afd0fa636ae81dbb04bec9a469ebfc635b5beb573ad344b03c2edd9bb8f'
START=date(2002,7,16)
DECISIONS=tuple(START+timedelta(days=i) for i in (*range(11),12,14,16,18))
BASE=tuple(date(2002,7,i) for i in range(11,16))
def sha(p):return sha256(p.read_bytes()).hexdigest()
def frozen():
    for line in (P/'BOUND.sha256').read_text(encoding='utf-8').splitlines():
        h,n=line.split('  ')
        where=P if n=='AUDIT_PLAN.md' else PROT
        assert sha(where/n)==h, n
def stream(data):
    """Follow regular FAT chains in the version-3 compound file."""
    assert sha256(data).hexdigest()==PIN and len(data)==242176
    assert data[:8]==bytes.fromhex('d0cf11e0a1b11ae1')
    assert unpack_from('<3H',data,26)==(3,65534,9)
    n,head=unpack_from('<2I',data,44)
    assert n==4
    sectors=[data[i:i+512] for i in range(512,len(data),512)]
    ids=unpack_from('<4I',data,76)
    fat=unpack('<512I',b''.join(sectors[i] for i in ids))
    def get(i):
        seen=set();chunks=[]
        while i!=0xfffffffe:
            assert i<len(sectors) and i not in seen
            chunks.append(sectors[i]);seen.add(i);i=fat[i]
        return b''.join(chunks)
    d=get(head)
    for pos in range(0,len(d),128):
        entry=d[pos:pos+128]
        if entry[66]!=2 or entry[:18]!='Workbook\x00'.encode('utf-16le'):continue
        start,size=unpack_from('<IQ',entry,116)
        assert size>=4096
        raw=get(start)
        assert size<=len(raw)<size+512
        return raw[:size]
    raise ValueError('No Workbook stream')
def recs(raw,i):
    while i+4<=len(raw):
        tag,sz=unpack_from('<HH',raw,i);i+=4
        v=raw[i:i+sz];i+=sz
        assert len(v)==sz
        if tag==10:return
        yield tag,v
    raise ValueError('Missing end of substream')
def globals_(raw):
    text=[];position=None
    for k,v in recs(raw,0):
        if k==0x85 and v[8:]==b'data':
            assert position is None
            position=unpack_from('<I',v)[0]
        if k==0xfc:
            n=unpack_from('<I',v,4)[0];j=8
            for _ in range(n):
                count,wide=unpack_from('<HB',v,j);j+=3
                assert wide in [0,1]
                stop=j+count*(wide+1)
                text.append(v[j:stop].decode('utf-16le' if wide else 'latin1'));j=stop
            assert j==len(v)
    assert position is not None and text
    return text,position
def rk(buf):
    n=unpack('<i',buf)[0]
    if n&2:x=n>>2
    else:x=unpack('<d',pack('<ii',0,n&-4))[0]
    return x/100 if n&1 else x
def extract(path=BOOK):
    frozen()
    raw=stream(path.read_bytes());text,where=globals_(raw)
    keep=set(range(4))|set(range(6,21));cells={}
    def add(row,col,x):
        if col not in keep:return
        assert (row,col) not in cells
        if isinstance(x,str):
            if x=='NaN':return
            assert row<2;cells[row,col]=x
        else:
            assert math.isfinite(x)
            cells[row,col]=F(str(x))
    for tag,b in recs(raw,where):
        if tag not in [0x203,0x27e,0xfd,0xbd,6,0x205]:continue
        row,col=unpack_from('<HH',b)
        if tag==0xbd:
            end=unpack_from('<H',b,len(b)-2)[0]
            v=list(iter_unpack('<H4s',b[4:-2]));assert len(v)==end-col+1
            for j,(_,buf) in enumerate(v,col):
                if j in keep:add(row,j,rk(buf))
        elif col in keep:
            if tag==0x27e:add(row,col,rk(b[6:10]))
            elif tag in [0x203,6]:
                if tag==6:assert (row,col)==(0,6) # depth only; read numeric cache
                add(row,col,unpack_from('<d',b,6)[0])
            elif tag==0xfd:add(row,col,text[unpack_from('<I',b,6)[0]])
            else:raise AssertionError((row,col,tag))
    assert [cells[1,k] for k in range(4)]==['MO','DY','HR','MIN']
    ids=[j for j in range(6,21) if 6<=cells[0,j]<=30]
    assert ids==list(range(7,20))
    depths=[cells[0,j] for j in ids];labels=[cells[1,j] for j in ids]
    assert depths==sorted(set(depths)) and len(set(labels))==13
    assert depths[0]==F('7.26') and depths[-1]==F('29.23') and labels[5]=='O' and depths[5]==F('16.43')
    count=Counter();rows=defaultdict(list);clocks=[]
    assert max(r for r,c in cells)==232
    for i in range(2,233):
        clockvalues=[cells[i,j] for j in range(4)]
        assert all(x.denominator==1 for x in clockvalues)
        t=datetime(2002,*map(int,clockvalues))
        count[t.date()]+=1;clocks.append(t)
        for k,j in enumerate(ids):
            if (i,j) in cells:rows[t.date(),k].append(cells[i,j])
    assert clocks==sorted(set(clocks))
    return depths,labels,dict(rows),dict(count)
def describe(path=BOOK):
    depths,labels,rows,count=extract(path)
    return {'source_sha256':sha(path),'source_rows':sum(count.values()),'dates':len(count),
            'ports':[{'index':i+1,'column':chr(i+72),'name':k,'depth_m':float(d),
              'observed':sum(len(v) for (date,j),v in rows.items() if i==j)} for i,(k,d) in enumerate(zip(labels,depths))]}
if __name__=='__main__':print(describe())
