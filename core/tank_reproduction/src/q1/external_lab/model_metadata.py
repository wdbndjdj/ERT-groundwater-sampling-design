"""HydroShare CC BY-NC 4.0, Foster & Singha: read ZIP directory and selected MODFLOW numerical inputs only.

Do not treat model cells as surveyed injection coordinates. No executable, model outputs,
source code or hidden content is read. Reject non-206 replies without consuming the body.
"""
import csv, json, zlib, hashlib, struct, sys, io
from pathlib import Path
from zipfile import ZipFile
import requests

ROOT=Path(__file__).resolve().parent/'tank'
SOURCE=next(f for f in json.loads((ROOT/'metadata.json').read_text(encoding='utf8'))['files'] if f['file_name']=='FlowTransportModels.zip')
URL=SOURCE['url'].replace('http:', 'https:')
N=SOURCE['size']
OUT=ROOT/'transport_metadata'
LIMIT=1900000
OFFLINE=False

def fetch_range(a,b,h):
    """Retry transient transport failures; never downgrade TLS or accept full responses."""
    import time
    from urllib3.exceptions import HTTPError
    for attempt in range(4):
        try:
            with requests.get(URL,headers=h,stream=True,timeout=(12,25)) as r:
                if r.status_code in (408,429,500,502,503,504):
                    r.raise_for_status()
                if r.status_code!=206 or r.headers.get('Content-Range')!=f'bytes {a}-{b-1}/{N}':
                    raise ValueError((r.status_code,r.headers.get('Content-Range')))
                raw=r.raw.read(b-a)
            if len(raw)!=b-a:
                raise EOFError('incomplete byte range')
            return raw
        except (requests.RequestException,HTTPError,EOFError) as exc:
            if attempt==3:
                raise
            print('Retrying range',a,b,type(exc).__name__,flush=True)
            time.sleep(2**(attempt+1))



def partial(a,b):
    """[a,b), keyed by absolute byte range and validated against central directory."""
    assert 0<=a<b<=N
    OUT.mkdir(parents=True,exist_ok=True)
    cache=OUT/('r%d_%d.blob'%(a,b))
    if not cache.exists():
        if OFFLINE:
            raise FileNotFoundError(f'Missing cached public ZIP range: {cache.name}')
        if not URL.startswith('https://www.hydroshare.org/'):
            raise ValueError('Expected HydroShare URL')
        assert sum(p.stat().st_size for p in OUT.glob('*.blob')) + b-a < LIMIT
        h={'Range':f'bytes={a}-{b-1}','Accept-Encoding':'identity'}
        raw=fetch_range(a,b,h)
        assert len(raw)==b-a
        cache.write_bytes(raw)
    data=cache.read_bytes()
    assert len(data)==b-a
    return data

def directory():
    tail=partial(N-22,N)
    magic,_,_,_,n,ds,start,comment=struct.unpack('<4sHHHHIIH',tail)
    assert magic==b'PK\x05\x06' and n==210 and ds==20935 and not comment
    assert start+ds==N-22
    z=ZipFile(io.BytesIO(partial(start,N)))
    records={q.filename:q for q in z.infolist() if not q.is_dir()}
    with (OUT/'directory.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(['name','size','compressed','zip_offset','crc32'])
        for q in records.values():
            q.header_offset+=start
            w.writerow([q.filename,q.file_size,q.compress_size,q.header_offset,f'{q.CRC:08x}'])
    return records

def read(q):
    assert Path(q.filename).suffix.lower() in ('.wel','.dis','.ssm','.bas','.btn')
    assert q.compress_size<500000 and q.file_size<10000000
    off=q.header_offset; h=partial(off,off+30)
    assert h.startswith(b'PK\x03\x04')
    namesize,extra=struct.unpack_from('<HH',h,26); offset=off+30+namesize+extra
    payload=partial(off+30,offset+q.compress_size)
    assert payload[:namesize].decode('ascii')==q.filename
    raw=payload[namesize+extra:]
    if q.compress_type==8: raw=zlib.decompress(raw,wbits=-15)
    assert len(raw)==q.file_size and zlib.crc32(raw)==q.CRC
    print(q.filename,'sha256:',hashlib.sha256(raw).hexdigest(),flush=True)
    return raw.decode('ascii')

if __name__=='__main__':
    directory_items=directory()
    for fn in sys.argv[1:]:print(read(directory_items[fn])[:2400])
