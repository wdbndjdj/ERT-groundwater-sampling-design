"""Optionally compare a local or freshly downloaded Zenodo archive to all 21 released inputs.

Only data members from inputs.csv are read. No files are extracted or executed.
The network is disabled unless --download is present; no original ZIP is retained.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryFile
from urllib.request import urlopen
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
URL = 'https://zenodo.org/api/records/7014792/files/inversion_inputs.zip/content'
SHA = '61a06086fae2a9dbf20d5b937caec674eddc1f5cd20627d49906981b651656a5'


def check(ok, text):
    if not ok:
        raise ValueError(text)


def verify(stream,info):
    h = hashlib.sha256()
    m = hashlib.md5(usedforsecurity=False)
    size = 0
    for block in iter(lambda:stream.read(1024*1024),b''):
        h.update(block)
        m.update(block)
        size += len(block)
    check(size==info['length']==159141202 and h.hexdigest()==info['sha256']==SHA and
          m.hexdigest()==info['md5'],'Original ZIP length, SHA-256 or MD5 mismatch')
    stream.seek(0)
    with (HERE/'inputs.csv').open(encoding='utf8',newline='') as f:
        rows=list(csv.DictReader(f))
    with ZipFile(stream) as full,ZipFile(HERE/'selected_tx2.zip') as subset:
        check(len(full.infolist())==info['entries'] and len(rows)==len(subset.infolist())==21,
              'Archive inventory changed')
        check({r['member'] for r in rows}==set(subset.namelist()),'Selected member set')
        for rec in rows:
            name=rec['member']
            data=full.read(name)
            check(name.lower().endswith('.tx2') and len(data)==int(rec['bytes']) and
                  hashlib.sha256(data).hexdigest()==rec['sha256'] and data==subset.read(name),
                  'Original input mismatch')
    print('PASS: full Zenodo ZIP',size,'bytes; all 21 released member bodies are identical.')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    option=ap.add_mutually_exclusive_group(required=True)
    option.add_argument('--archive',type=Path,help='Local complete inversion_inputs.zip')
    option.add_argument('--download',action='store_true',help='Download 159141202 bytes to a temporary file')
    a=ap.parse_args()
    source=json.loads((HERE/'source_rights.json').read_bytes())['original']
    check(source['url']==URL and source['sha256']==SHA,'Bad provenance record')
    if a.archive:
        with a.archive.open('rb') as f:
            verify(f,source)
    else:
        with TemporaryFile() as temp:
            with urlopen(URL,timeout=90) as r:
                check(r.status==200,'Zenodo HTTP status')
                for chunk in iter(lambda:r.read(1024*1024),b''):
                    check(temp.tell()+len(chunk)<=159141202,'Unexpected download length')
                    temp.write(chunk)
            temp.seek(0)
            verify(temp,source)

