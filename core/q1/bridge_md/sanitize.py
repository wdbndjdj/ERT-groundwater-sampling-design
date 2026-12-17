"""Deterministic, metadata-only redaction of USDA Ag Data Commons v1 inputs."""
from __future__ import annotations

import hashlib
import io
import json
import re
from xml.etree import ElementTree
import zipfile

DOI = '10.15482/USDA.ADC/28849928.v1'
API = 'https://api.figshare.com/v2/articles/28849928/versions/1'
ROSTER_SHA = 'b716ced0d5ffd89c16f41f5eeadfb9b0db3a3a385aaa7068fb103b0237d40733'
BOOKS = ('Lysimeter and well locations.xlsx','conc_data_by_depth.xlsx')
FOLDERS = {'3D Timelapse Electrical Resistivity Imaging','Tracer data','Hydrological Data'}
FILES = {*(f't{i:02d}.csv' for i in range(1,16)),*BOOKS,'ERI Electrode position.csv',
         'electrode_loc_fanned.csv','3D tl ERI.txt','tracer notes.txt',
         'UMES_sprinkler_site_map_FINAL_11.16.2022.jpg'}
SAFE_KEYS = ('doi','version','license','files','folder_structure')
FILE_KEYS = ('id','name','size','computed_md5','supplied_md5','download_url')
FIXED_DATE = (2000,1,1,0,0,0)


def require(test, error):
    if not test:
        raise ValueError(error)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def md5(data):
    return hashlib.md5(data,usedforsecurity=False).hexdigest()


def private_markers(data):
    pattern = (rb'(?i)(?<!\w)[a-z]:[\\/]|[\\/]users[\\/]|/home/|file:/{1,3}|'
               rb'[\\/]appdata[\\/]|[\w.+-]+@[a-z0-9.-]+\.[a-z]{2,}|'
               rb'-----BEGIN [A-Z ]*PRIVATE KEY-----|(?:password|passwd|api_key)\s*[:=]\s*\S+')
    return bool(re.search(pattern,data))


def serialize(obj):
    return (json.dumps(obj,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode('utf8')


def slim_metadata(data):
    larger = json.loads(data)
    small = {k:larger[k] for k in SAFE_KEYS}
    require(small['doi']==DOI and small['version']==1 and small['license']['name']=='CC0',
            'Repository identity')
    small['files'] = [{k:f[k] for k in FILE_KEYS}
                      for f in sorted(larger['files'],key=lambda item:item['id'])]
    rows = [(f['id'], f['name'], f['size'], f['computed_md5'],
             small['folder_structure'][str(f['id'])]) for f in small['files']]
    require(len(rows)==len(small['folder_structure'])==366,'Repository inventory')
    require(sha(json.dumps(rows,ensure_ascii=False,separators=(',',':')).encode())==ROSTER_SHA,
            'V1 roster hash')
    for f in small['files']:
        require(f['download_url']==f"https://ndownloader.figshare.com/files/{f['id']}"
                and f['computed_md5']==f['supplied_md5'],'Unexpected metadata')
    output = serialize(small)
    require(not private_markers(output),'Unexpected contact or path in metadata')
    return output


def selected(metadata):
    meta = json.loads(slim_metadata(metadata))
    entries = [f for f in meta['files'] if f['name'] in FILES and
               meta['folder_structure'][str(f['id'])] in FOLDERS]
    require({r['name'] for r in entries}==FILES and len(entries)==22,'Selected file count')
    return entries


def zip_member(name,data,archive):
    info = zipfile.ZipInfo(name,FIXED_DATE)
    info.create_system = 3
    info.external_attr = 0o100644 << 16
    archive.writestr(info,data,compress_type=zipfile.ZIP_STORED)


def clean_book(data):
    """Preserve all worksheet, name, string, chart, formula and value XML bytes."""
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        names = z.namelist()
        require(len(names)==len(set(names)) and z.testzip() is None,'Workbook ZIP')
        contents = {n:z.read(n) for n in names}
    baseline = contents.copy()
    key = 'xl/workbook.xml'
    path = rb'<mc:AlternateContent\b[^>]*>\s*<mc:Choice\b[^>]*>\s*<x15ac:absPath\b[^>]*/>\s*</mc:Choice>\s*</mc:AlternateContent>'
    contents[key], count = re.subn(path,b'',contents[key])
    require(count==1,'Unexpected absolute-path metadata')
    key = 'docProps/core.xml'
    for tag in (b'dc:creator',b'cp:lastModifiedBy'):
        contents[key], count = re.subn(b'<'+tag+b'>[^<>]*</'+tag+b'>',b'',contents[key])
        require(count==1,'Unexpected creator metadata')
    changed = sorted(n for n in names if contents[n]!=baseline[n])
    require(changed==['docProps/core.xml','xl/workbook.xml'],'Unexpected XML change')
    target = io.BytesIO()
    with zipfile.ZipFile(target,'w') as z:
        for name in sorted(names):
            if name.endswith(('.xml','.rels')):
                ElementTree.fromstring(contents[name])
            require(not private_markers(contents[name]),'Path/contact marker after workbook sanitization')
            zip_member(name,contents[name],z)
    with zipfile.ZipFile(io.BytesIO(target.getvalue())) as z:
        require({n:z.read(n) for n in z.namelist()}==contents,'Workbook round trip')
    return target.getvalue()


def semantic_check(before,after):
    """Check formulas and cached scalar values in addition to XML-part equality."""
    from openpyxl import load_workbook
    def view(payload,data_only):
        wb = load_workbook(io.BytesIO(payload),read_only=True,data_only=data_only,keep_links=False)
        try:
            return {ws.title:tuple(tuple((cell.data_type,cell.value) for cell in row)
                                  for row in ws.iter_rows()) for ws in wb.worksheets}
        finally:
            wb.close()
    checks = {}
    for values_only in (False,True):
        a,b = view(before,values_only),view(after,values_only)
        require(a==b,'Workbook semantic discrepancy')
        cells = [v for sheet in a.values() for row in sheet for v in row if v[1] is not None]
        checks['cached_values' if values_only else 'formulas_and_literals'] = {
            'sheets':len(a),'nonblank_cells':len(cells),'formulas':sum(c[0]=='f' for c in cells),
            'numeric':sum(c[0]=='n' for c in cells),'unchanged':True}
    with zipfile.ZipFile(io.BytesIO(before)) as a,zipfile.ZipFile(io.BytesIO(after)) as b:
        unchanged = sorted(k for k in a.namelist() if a.read(k)==b.read(k))
        require(set(a.namelist())==set(b.namelist()) and
                set(a.namelist())-set(unchanged)=={'docProps/core.xml','xl/workbook.xml'},
                'Unexpected workbook members')
        checks['unchanged_xml_parts']=len(unchanged)
        checks['all_data_parts_exact']=True
    return checks
