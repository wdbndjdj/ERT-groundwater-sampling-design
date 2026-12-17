"""Small read-only parser for numeric BIFF8 cells in the specific HydroShare archive.
No macros, external links or formulas are executed. Only formula caches are read.
Not a general Excel reader. Only intended for immutable, checksummed input files.
"""
import struct

def u32(b,p=0):return struct.unpack_from('<I',b,p)[0]
def u16(b,p=0):return struct.unpack_from('<H',b,p)[0]
def f64(b,p=0):return struct.unpack_from('<d',b,p)[0]
def workbook_bytes(blob):
    assert blob.startswith(bytes.fromhex('D0CF11E0A1B11AE1'))
    assert u16(blob,30)==9 and u32(blob,44)<=109 and len(blob)<20000000
    def sector(i):
        assert 0<=i<len(blob)//512-1
        return blob[(i+1)*512:(i+2)*512]
    fat=[]
    for j in range(u32(blob,44)):
        fat.extend(struct.unpack('<128I',sector(u32(blob,76+4*j))))
    def chain(start):
        seen=set()
        while start!=0xfffffffe:
            assert start not in seen
            seen.add(start)
            yield sector(start)
            start=fat[start]
    directory=b''.join(chain(u32(blob,48)))
    for p in range(0,len(directory),128):
        n=u16(directory,p+64)
        if n<2:continue
        title=directory[p:p+n-2].decode('utf-16le')
        if title not in ('Workbook','Book'): continue
        size=u32(directory,p+120)
        assert size>=4096
        wb=b''.join(chain(u32(directory,p+116)))[:size]
        assert len(wb)==size
        return wb
    raise ValueError("Workbook stream not found")

def records(wb,pos=0):
    while pos+4<=len(wb):
        kind,n=struct.unpack_from('<HH',wb,pos)
        if kind==0x000a:return
        data=wb[pos+4:pos+4+n]
        assert len(data)==n
        yield kind,data
        pos+=4+n

def sheets(wb):
    return [(v[8:8+v[6]*(1+(v[7]&1))].decode('utf-16le' if v[7]&1 else 'latin-1'),u32(v)) for k,v in records(wb) if k==0x85]

def strings(wb):
    values=[]
    for k,b in records(wb):
        if k!=0xfc: continue
        p=8
        for _ in range(u32(b,4)):
            n=u16(b,p)
            f=b[p+2]
            assert f in (0,1)
            p+=3
            n=n*(1+f)
            values.append(b[p:p+n].decode('utf-16le' if f else 'latin-1'))
            p+=n
        assert p==len(b)
    return values

def rk(v):
    val=(v if v<0x80000000 else v-0x100000000)>>2 if v&2 else f64(struct.pack('<II',0,v&0xfffffffc))
    return val/100 if v&1 else val

def worksheet(blob,index=0):
    wb=workbook_bytes(blob)
    named,pos=sheets(wb)[index]
    table={}
    global_strings=strings(wb)
    for k,v in records(wb,pos):
        if k==0x200:
            assert u32(v,4)<=8000 and u16(v,10)<=100
        if k not in (0x203,0x27e,0xbd,0xfd,0x06,0x205):continue
        rr,cc=struct.unpack_from('<HH',v)
        row=table.setdefault(rr,{})
        if k==0x203:val=f64(v,6)
        elif k==0x27e:val=rk(u32(v,6))
        elif k==0xbd:
            last=u16(v,len(v)-2)
            assert last>=cc and len(v)==6*(last-cc+2)
            for col in range(cc,last+1):row[col]=rk(u32(v,6*(col-cc+1)))
            continue
        elif k==0xfd:val=global_strings[u32(v,6)]
        elif k==0x06:
            assert v[12:14]!=b'\xff\xff'
            val=f64(v,6)
        else:raise ValueError((rr,cc,v))
        row[cc]=val
    ncols=max((max(row)+1 for row in table.values()),default=0)
    return [[table.get(i,{}).get(j) for j in range(ncols)] for i in range(max(table,default=-1)+1)]
