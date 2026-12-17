"""Optional verification of the selected public DOI files; no network by default.

Never loads or runs downloaded code. Recovery always requires a nonexistent
directory. In particular, the explicit original-workbook mode can restore
publicly deposited author and local path metadata and is not for redistribution.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import time

from sanitize import API,DOI,BOOKS,clean_book,md5,require,selected,serialize,sha,slim_metadata

HERE = Path(__file__).resolve().parent
DATACITE = 'https://api.datacite.org/dois/'+DOI


def get(url,limit):
    import requests
    for attempt in range(3):
        try:
            with requests.get(url,timeout=(10,25),stream=True) as r:
                require(r.status_code==200, f'HTTP {r.status_code}')
                data=bytearray()
                for chunk in r.iter_content(65536):
                    data.extend(chunk)
                    require(len(data)<=limit,'Response too large')
                return bytes(data)
        except Exception as e:
            if attempt==2:
                # Suppress any signed redirect parameters in HTTP exception objects.
                raise RuntimeError('Failed reading public endpoint '+url+' ('+type(e).__name__+')') from None
            time.sleep(1+attempt)


def run(args):
    if not args.verify_doi:
        raise SystemExit('Offline by default. Use --verify-doi explicitly for repository verification.')
    if args.restore_raw:
        require(not os.path.lexists(args.restore_raw),'Refusing an existing recovery directory')
    if args.report:
        require(not os.path.lexists(args.report),'Report already exists')
        require(not args.restore_raw or not args.report.resolve().is_relative_to(args.restore_raw.resolve()),
                'Report must be outside the recovery directory')
    require(not args.original_workbooks or args.restore_raw,'Original mode needs --restore-raw NEW')
    with (HERE/'inventory.csv').open(encoding='utf8',newline='') as stream:
        table={r['path']:r for r in csv.DictReader(stream)}
    meta=get(API,1024*1024)
    small=slim_metadata(meta)
    require(sha(small)==table['data/raw/article_v1.json']['release_sha256'],
            'Repository metadata affecting the selected roster changed')
    cross=json.loads(get(DATACITE,1024*1024))['data']['attributes']
    require(cross['doi'].lower()==DOI.lower() and cross['url'].endswith('/28849928/1'),
            'DataCite version mismatch')
    files=selected(small)
    def one(f):
        rel='data/raw/'+f['name']
        item=table[rel]
        require(int(item['file_id'])==f['id'],'Source ID mismatch')
        fetch=not args.only_workbooks or f['name'] in BOOKS
        if fetch:
            raw=get(f['download_url'],f['size'])
        else:
            raw=(HERE/'seed'/rel).read_bytes()
        require(len(raw)==f['size'] and sha(raw)==item['original_sha256'] and
                md5(raw)==f['computed_md5'],'Repository digest mismatch: '+rel)
        distributed=clean_book(raw) if f['name'] in BOOKS else raw
        require(sha(distributed)==item['release_sha256'],'Sanitized bytes differ: '+rel)
        return (dict(id=f['id'],name=f['name'],source='HTTP 200' if fetch else 'unchanged local seed',
                     bytes=len(raw),md5_match=True,sha256_match=True,release_match=True),
                raw if args.original_workbooks else distributed)
    with ThreadPoolExecutor(max_workers=2) as pool:
        results=list(pool.map(one,files))
    checked=[info for info,_ in results]
    report=dict(doi=DOI,checked_at_utc=datetime.now(timezone.utc).isoformat(timespec='seconds'),
                datacite_version_endpoint=DATACITE,datacite_status=200,metadata_endpoint=API,
                metadata_status=200,repository_files=366,license='CC0 1.0',
                metadata_current_sha256=sha(meta),sanitized_metadata_sha256=sha(small),
                remote_files=sum(entry['source']=='HTTP 200' for entry in checked),
                total_selected_bytes=sum(entry['bytes'] for entry in checked),files=checked,
                writes_original_workbooks=bool(args.original_workbooks))
    if args.restore_raw:
        dest=args.restore_raw
        dest.mkdir(exist_ok=False,parents=True)
        for name,data in [('article_v1.json',small),*((f['name'],v) for f,v in results)]:
            target=dest/name
            require(target.resolve().parent==dest.resolve(),'Invalid destination')
            with target.open('xb') as fp:
                fp.write(data)
            require(target.read_bytes()==data,'Restored bytes differ')
    if args.report:
        with args.report.open('xb') as f:
            f.write(serialize(report))
    print('DataCite and Figshare v1: HTTP 200;',report['remote_files'],'members downloaded;',
          len(files),'matched by size, MD5, original and distributed SHA-256')
    if args.original_workbooks:
        print('Original workbook metadata restored privately. Do not distribute this directory.')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify-doi',action='store_true',help='Allow repository requests')
    ap.add_argument('--only-workbooks',action='store_true',
                    help='Retrieve only the two XLSX members; verify other files from seed')
    ap.add_argument('--restore-raw',type=Path,metavar='NEW',help='Create a new raw-input directory')
    ap.add_argument('--original-workbooks',action='store_true',
                    help='Explicit private restoration of original workbook metadata')
    ap.add_argument('--report',type=Path,metavar='NEW',help='Write a new non-sensitive verification report')
    run(ap.parse_args())
