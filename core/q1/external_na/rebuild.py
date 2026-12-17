"""Cape Cod: rebuild original import and water summaries. Offline unless --download."""
from argparse import ArgumentParser
from pathlib import Path,PurePosixPath
from tempfile import TemporaryDirectory
from zipfile import ZipFile,BadZipFile
import json,subprocess,sys
from fetch_cape import ROOT,REQUIRED,FILES,DOI,fetch,checked_read,validate

if not __debug__:
    raise RuntimeError("Do not use -O: integrity checks are required.")

def unbundle(source,dest):
    """Read only exact, pinned members; ignore other files, never extract a path."""
    if not source.is_file():raise FileNotFoundError(source)
    if source.name in REQUIRED:
        raise ValueError('Use --raw DIRECTORY for the three original files, not --zip for one of them.')
    seen={}
    with ZipFile(source) as z:
        for entry in z.infolist():
            p=PurePosixPath(entry.filename.replace('\\','/'))
            if entry.is_dir() or p.name not in REQUIRED or '__MACOSX' in p.parts:continue
            if p.is_absolute() or '..' in p.parts or any(':' in part for part in p.parts):
                raise ValueError('Unsafe input path')
            if p.name in seen:raise ValueError(f'Ambiguous input: more than one {p.name}')
            if entry.file_size!=FILES[p.name][0] or entry.flag_bits&1:
                raise ValueError(f'Unexpected size or encrypted member: {p.name}')
            seen[p.name]=entry
        if set(seen)!=set(REQUIRED):
            raise ValueError('Missing original files: '+', '.join(sorted(set(REQUIRED)-set(seen))))
        for name in REQUIRED:
            with z.open(seen[name]) as handle:
                body=handle.read(FILES[name][0]+1)
            validate(name,body)
            (dest/name).write_bytes(body)

def run(script,*args):
    subprocess.run([sys.executable,'-B','-S','-X','utf8',str(ROOT/script),*map(str,args)],cwd=ROOT,check=True)

def main():
    p=ArgumentParser(description=__doc__)
    inputs=p.add_mutually_exclusive_group()
    inputs.add_argument('--download',action='store_true',help='Retrieve the pinned public DOI inputs to raw/ by HTTPS')
    inputs.add_argument('--raw',type=Path,help='Offline directory containing the three unchanged original files (default: raw/)')
    inputs.add_argument('--zip',type=Path,help='Offline outer ZIP containing all three unchanged files, e.g. a repository bag')
    p.add_argument('--output-root',type=Path,default=ROOT,help='Base for derived/, water_analysis/ and hydro_time_results/')
    opts=p.parse_args()
    base=opts.output_root.resolve();base.mkdir(exist_ok=True,parents=True)
    print(f'K. Singha (2019) | https://doi.org/{DOI} | CC BY-NC 4.0 | original data not bundled',flush=True)
    raw=(opts.raw or ROOT/'raw').resolve()
    if opts.download:fetch(raw)
    with TemporaryDirectory(dir=base,prefix='cape_read_') as tmp:
        if opts.zip:
            raw=Path(tmp);unbundle(opts.zip.resolve(),raw)
        for name in REQUIRED:
            if not (raw/name).is_file():
                raise FileNotFoundError(f'{name} not found; supply all three originals with --raw DIR or --zip FILE, or use --download.')
            checked_read(raw/name)
        derived=base/'derived';water=base/'water_analysis';dates=base/'hydro_time_results'
        run('import_cape.py','--raw',raw,'--output',derived)
        run('audit_cape.py','--derived',derived)
        run('water_markers.py','--derived',derived,'--output',water)
        run('audit_water.py','--derived',derived,'--output',water)
        run('hydro_time/water_days.py','--derived',derived,'--output',dates)
        run('hydro_time/attach_dates.py','--raw',raw,'--output',dates)
        run('hydro_time/clock_audit.py','--raw',raw,'--output',dates)
        assert json.loads((derived/'audit.json').read_text(encoding='utf-8'))['input_sha256']=={k:FILES[k][2] for k in REQUIRED}
        print('Verified Cape Cod reconstruction:',base,flush=True)

if __name__=='__main__':
    try:main()
    except (OSError,ValueError,BadZipFile,subprocess.CalledProcessError) as e:
        sys.exit('Cape Cod reconstruction stopped: '+str(e))
