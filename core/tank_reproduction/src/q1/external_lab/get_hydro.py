"""Download named public HydroShare input files and verify sizes; never extract or execute code."""
from pathlib import Path
import sys, json, csv, hashlib, os, time, requests, re
from zipfile import ZipFile
from urllib.parse import urlsplit

ROOT=Path(__file__).resolve().parent
IDS={'tank':'2a2ccab0b4ff4c9f9be97a9aff4f0b27'}
def get(url,timeout=45):
    for retry in range(3):
        try:
            r=requests.get(url,timeout=(12,timeout),stream=True)
            r.raise_for_status()
            return r
        except requests.RequestException:
            if retry==2:raise
            time.sleep(2+retry)

def meta(code):
    d=ROOT/code
    d.mkdir(parents=True,exist_ok=True)
    base='https://www.hydroshare.org/hsapi/resource/'+IDS[code]+'/'
    files=get(base+'files/?count=500').json()['results']
    desc=get(base+'scimeta/elements').json()
    out={k:v for k,v in desc.items() if k in ['title','description','dates','identifiers','rights','relations','subjects','citation']}
    out['creators']=[c['name'] for c in desc.get('creators',[])]
    out['source']='https://www.hydroshare.org/resource/'+IDS[code]+'/'
    out['files']=files
    (d/'metadata.json').write_text(json.dumps(out,indent=2,ensure_ascii=False),encoding='utf8')
    return files

def copy(code,names):
    d=ROOT/code
    files=meta(code) if not (d/'metadata.json').is_file() else json.loads((d/'metadata.json').read_text(encoding='utf8'))['files']
    for name in names:
        row=next(i for i in files if i['file_name']==name)
        path=d/name
        assert path.parent==d and row['size']<95_000_000
        url=row['url'].replace('http:','https:',1)
        assert urlsplit(url).netloc in ('www.hydroshare.org','hydroshare.org')
        if not path.exists():
            tmp=path.with_suffix('.partial')
            print('fetching',name,row['size'],flush=True)
            with get(url,90) as resp, tmp.open('wb') as f:
                for piece in resp.iter_content(2**18):
                    f.write(piece)
                    assert f.tell()<=row['size']
            assert tmp.stat().st_size==row['size']
            tmp.replace(path)
        assert path.stat().st_size==row['size']
        with path.open('rb') as f: sha=hashlib.file_digest(f,'sha256').hexdigest()
        with path.open('rb') as f: md5=hashlib.file_digest(f,'md5').hexdigest()
        ch=row['checksum']
        if re.fullmatch(r'[0-9a-f]{32}',ch):assert md5==ch
        elif ch.endswith('-1'):assert hashlib.md5(bytes.fromhex(md5)).hexdigest()+'-1'==ch
        (d/(name+'.hashes.json')).write_text(json.dumps(dict(url=url,sha256=sha,md5=md5,server=ch,size=path.stat().st_size),indent=2),encoding='utf8')
        print(name,path.stat().st_size,sha,flush=True)
        if name.endswith('.zip'):
            with ZipFile(path) as z, (d/(name+'.list.csv')).open('w',newline='',encoding='utf-8') as f:
                w=csv.writer(f);w.writerow(['path','size','packed','crc32'])
                for q in z.infolist():
                    if not q.is_dir():w.writerow([q.filename, q.file_size, q.compress_size, f'{q.CRC:08x}'])

if __name__=='__main__':
    copy(sys.argv[1],sys.argv[2:])
