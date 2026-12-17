"""Rebuild the minimal Maryland dependency tree offline into a NEW directory.

Called with --out /path/to/ert_stage2. The independent q1/ folder belongs next
to ert_stage2/. The six numerical exports are regenerated, not copied.
"""
from __future__ import annotations

import os
import sys
sys.dont_write_bytecode=True
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS',
            'NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'

import argparse
import csv
import json
from pathlib import Path
import platform
from tempfile import TemporaryDirectory
from sanitize import BOOKS,DOI,ROSTER_SHA,md5,require,serialize,sha,slim_metadata,selected

HERE=Path(__file__).resolve().parent


def inventory():
    with (HERE/'inventory.csv').open(encoding='utf-8',newline='') as stream:
        rows=list(csv.DictReader(stream))
    items={r['path']:r for r in rows}
    require(len(items)==len(rows)==46,'Inventory length')
    require(sum(r['role']=='regenerate' for r in rows)==6,'Regeneration list')
    for name in items:
        require(not Path(name).is_absolute() and '..' not in Path(name).parts
                and '\\' not in name and ':' not in name,'Unsafe inventory name')
    return items


def validate(folder,items,include_generated):
    checked=0
    for name,rec in items.items():
        if not include_generated and rec['role']=='regenerate':
            continue
        p=folder/name
        require(p.resolve().is_relative_to(folder.resolve()) and p.is_file(),f'Missing {name}')
        require(p.stat().st_size==int(rec['release_bytes']) and sha(p.read_bytes())==rec['release_sha256'],
                'Release hash mismatch: '+name)
        checked+=1
    raw=folder/'data/raw'
    small=(raw/'article_v1.json').read_bytes()
    require(slim_metadata(small)==small,'Minimal version record')
    for r in selected(small):
        b=(raw/r['name']).read_bytes()
        rec=items['data/raw/'+r['name']]
        require(r['computed_md5']==rec['source_md5'] and str(r['id'])==rec['file_id'],'Roster mismatch')
        if r['name'] in BOOKS:
            require(rec['role']=='redacted_workbook' and rec['release_sha256']!=rec['original_sha256'],
                    'Redaction record')
        else:
            require(md5(b)==r['computed_md5'] and len(b)==r['size'],'Original data mismatch')
    return checked


def copy_file(source,target):
    target.parent.mkdir(parents=True,exist_ok=True)
    with target.open('xb') as w:
        w.write(source.read_bytes())


def reconstruct(stage,items):
    """Use the original parsing routines without the legacy 28-attachment downloader."""
    import numpy as np
    import scipy
    sys.path.insert(0,str(stage))
    import ertio
    import split_audit as groups
    import identifiability as modes
    import ertstudy as study
    for module in [ertio,groups,modes,study,sys.modules['run_field'],sys.modules['dc3d']]:
        require(Path(module.__file__).resolve().parent==stage,'Imported an external study module')
    ertio.OUT.mkdir(parents=True,exist_ok=True)
    meta=ertio.roster(ertio.META.read_bytes())
    # ertio.check expects a 366-record inventory, historically for a larger
    # 28-file subset. Supply an explicit 22-file release inventory for this
    # temporary check. The 366 files themselves are NOT required or downloaded.
    with ertio.output_csv('source_manifest.csv',['file_id','name','selected','role','release_sha256']) as w:
        used={r['file_id']:r for r in items.values() if r['file_id']}
        for f in meta['files']:
            selected_rec=used.get(str(f['id']),{})
            w.writerow([f['id'],f['name'],int(bool(selected_rec)),
                        selected_rec.get('role','not included'),selected_rec.get('release_sha256','')])
    n,nkeys=ertio.convert(ertio.electrodes())
    ertio.check(n,nkeys)
    require(n==5174 and nkeys==2535,'Unexpected survey dimensions')
    tabs=groups.data_tables()
    groups.check_join(tabs['rows.csv'])
    products=groups.serialize(tabs)
    groups.OUT.mkdir(parents=True,exist_ok=True)
    for name in ('pair_folds.csv','rows.csv'):
        (groups.OUT/name).write_bytes(products[name])
    U,records=modes.mode_basis()
    modes.OUT.mkdir(parents=True,exist_ok=True)
    (modes.OUT/'basis.csv').write_bytes(modes.encoded({'basis.csv':records})['basis.csv'])
    pairs=study.load_pairs()
    lin=study.linear(pairs)
    study.report_mask(pairs,lin)
    covers={e:(lin.ok & pairs.ok[e-1] & pairs.ok[e+1]) for e in study.CFG['bracketed']}
    common=np.logical_and.reduce(list(covers.values()))
    require([int(common.sum()),int(covers[3].sum()),int(covers[9].sum())]==[1810,1932,1947],
            'Window eligibility')
    require(lin.S.shape==(2347,257) and U.shape==(257,4),'Model dimensions')
    for name,r in items.items():
        if r['role']=='regenerate':
            result=sha((stage/name).read_bytes())
            require(result==r['original_sha256']==r['release_sha256'],
                f'Non-identical reconstruction of {name}; got {result}. Check the published software versions.')
            print('REBUILT',name,result)
    count=validate(stage,items,True)
    return dict(version=1,doi=DOI,roster_sha256=ROSTER_SHA,raw_members=22,raw_unmodified=20,
                raw_metadata_redacted_workbooks=2,seed_files=40,generated_files=6,ready_files=count,
                surveys=15,measurements=15*n,unique_keys=nkeys,simple_keys=len(pairs.keys),
                mask_counts={f't{e:02d}':int(m.sum()) for e,m in covers.items()},
                common=int(common.sum()),spatial_columns=lin.S.shape[1],
                mesh_screen=int(lin.ok.sum()),model_grid_cells=lin.cells,
                columns_mapped=['uniform','screen_gaussian','shallow_sheet','west_translation'],
                numerical_inputs_only=True,statistical_refits=0,
                python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                generated={name:r['release_sha256'] for name,r in items.items() if r['role']=='regenerate'})


def build(seed,out,report):
    require(not out.exists() and not out.is_symlink(),'A new output directory is required')
    require(not out.is_relative_to(seed),'Output cannot be inside the input seed')
    if report:
        require(not report.exists() and not report.is_relative_to(out),'Report must be new and outside --out')
    items=inventory()
    require(validate(seed,items,False)==40,'Missing seed input')
    print('Verified 40 seed files, 22 public data members; offline, no legacy acquisition.')
    out.parent.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(prefix='md_rebuild_',dir=out.parent) as tmp:
        stage=Path(tmp).resolve()/'ert_stage2'
        for name,r in items.items():
            if r['role']!='regenerate':
                copy_file(seed/name,stage/name)
        result=reconstruct(stage,items)
        out.mkdir(exist_ok=False)
        for name in items:
            copy_file(stage/name,out/name)
        verify_count=validate(out,items,True)
    require(verify_count==46,'Output count')
    if report:
        with report.open('xb') as f:
            f.write(serialize(result))
    print('OK: 46 files reopened; all six reconstructed exports match the original SHA-256.')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--seed',type=Path,default=HERE/'seed')
    ap.add_argument('--out',type=Path,required=True,metavar='NEW')
    ap.add_argument('--report',type=Path,metavar='NEW')
    args=ap.parse_args()
    require(not os.path.lexists(args.out),'A new output directory is required')
    require(not args.report or not os.path.lexists(args.report),'Report must be new')
    build(args.seed.resolve(),args.out.resolve(),args.report.resolve() if args.report else None)
