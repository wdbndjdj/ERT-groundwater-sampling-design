"""Reproduce the controlled-tank supplement in a separate private working tree."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
REF = ROOT / 'reference'
SOURCE = ROOT / 'src'
TEAM = Path('q1/external_lab/tank')
ZIP = '3D_tank_well_and_electrode_locations.zip'
DOI_ID = '2a2ccab0b4ff4c9f9be97a9aff4f0b27'
EXPECTED = {
    ZIP: (89235123, 'a59b6ae693b8208b80c90647a0031f13'),
    'FlowTransportModels.zip': (751494629, '964e1eb5fd0aed18074eddf94e31574a'),
}
TABLES = {'controls':330, 'embedded_ec':24, 'held_lines':600, 'risk':30, 'spatial_ec':144, 'timeline':546}
TOLERANCE = 1.e-7


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def hashes(manifest):
    result = {}
    for line in manifest.read_text(encoding='utf8').splitlines():
        h, name = line.split('  ', 1)
        require(len(h) == 64 and name not in result and '..' not in Path(name).parts
                and not Path(name).is_absolute(), name)
        result[name] = h
    return result


def verify_files(base, manifest):
    for name, h in manifest.items():
        p = base / name
        require(p.resolve().is_relative_to(base) and digest(p) == h, 'SHA-256 mismatch: ' + name)


def verify_source(source):
    m = json.loads((source / 'metadata.json').read_text(encoding='utf8'))
    require(m['source'].rstrip('/') == 'https://www.hydroshare.org/resource/' + DOI_ID, 'dataset identifier')
    require('creativecommons.org/licenses/by-nc/4.0/' in m['rights'].lower(), 'check source rights')
    for name, expected in EXPECTED.items():
        f = next(r for r in m['files'] if r['file_name'] == name)
        require((f['size'], f['checksum']) == expected, 'check source version: ' + name)
        require(f['url'].replace('http:', 'https:', 1) == m['source'].rstrip('/') + '/data/contents/' + name,
                'unexpected source URL')


def command(cwd, *args):
    env = os.environ.copy()
    for k in ('PYTHONPATH', 'PYTHONHOME', 'PYTHONOPTIMIZE'):
        env.pop(k, None)
    for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        env[k] = '1'
    env.update(PYTHONIOENCODING='utf-8', PYTHONHASHSEED='0')
    cmd = [sys.executable, '-B', *map(str, args)]
    print('\n>', cwd, ' '.join(cmd), flush=True)
    subprocess.run(cmd, cwd=cwd, env=env, check=True)


def numeric_check(reference, observed):
    require(len(reference) == len(observed), 'table length')
    maximum = 0.
    for i, (a,b) in enumerate(zip(reference, observed, strict=True)):
        require(list(a) == list(b), 'columns')
        for k,v in a.items():
            if v == b[k]:
                continue
            require(v and ('.' in v or 'e-' in v or 'e+' in v), ('label/count', i, k, v, b[k]))
            x, y = float(v), float(b[k])
            err = abs(x - y)
            require(math.isfinite(err) and err <= TOLERANCE, (i, k, x, y))
            maximum = max(maximum, err)
    return maximum


def read_csv(path):
    with path.open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


def typeset(risk):
    """Populate the manuscript table from regenerated, unrounded risks."""
    rows = {(r['run'], r['phase']): r for r in read_csv(risk) if r['setting'] == 'main'}
    specs = [('Nominal, 148', 'Injection', 'nominal_148', 'on'),
             ('Exclusion, 148', 'Injection', 'excluded_148', 'on'),
             ('Both, 148', 'Washout', 'nominal_148', 'off_all'),
             ('Exclusion, 152', 'Pre-control', 'excluded_152', 'pre_control'),
             ('Exclusion, 152', 'Injection', 'excluded_152', 'on'),
             ('Exclusion, 152', 'Washout', 'excluded_152', 'off_all')]
    fields = ('B','K','F','local_BF_in_B_pct','fixed_FK_in_B_pct')
    for field in fields:
        require(abs(float(rows['nominal_148','off_all'][field]) -
                    float(rows['excluded_148','off_all'][field])) <= 1.e-10, 'common washout')
    text = (REF / 'tank.tex').read_text(encoding='utf8').splitlines(keepends=True)
    for label, period, variant, phase in specs:
        prefix = label + ' & ' + period + ' & '
        i, = [j for j,s in enumerate(text) if s.startswith(prefix)]
        v = rows[variant, phase]
        vals = [format(float(v[k]),'.4f') for k in fields[:3]]
        vals += ['$' + format(float(v[k]),'+.3f') + '$' for k in fields[3:]]
        text[i] = prefix + ' & '.join(vals) + r'\\' + '\n'
    result = ''.join(text).encode('utf8')
    require(result == (REF / 'tank.tex').read_bytes(), 'typeset values differ from published table')
    return result


def verify_outputs(tank, numerical):
    info = json.loads((tank / 'readback.json').read_text(encoding='utf8'))
    require(info['records']['long_rows'] == 296340 and info['records']['rejected_scans'] == 46,
            'measurement totals')
    require(info['records']['raw_sha256'] == digest(tank / ZIP), 'workbook hash')
    for variant, count in (('nominal',148), ('same_keys',148), ('new_support',152)):
        r = info[variant]
        require((r['keys'], r['predicted_fold_models'], r['inner_decisions'], r['period_rows'],
                 r['n_independent_BFGS']) == (count,2184,208,110,72), variant)
        require(max(r['max_abs_endpoint_reproduction_error'], r['max_abs_period_error']) < 1.e-9 and
                r['max_abs_prediction_diff'] < 1.e-5, 'independent prediction checks')
    ext = info['external_channels']
    require((ext['recomputed_spatial_correlations'], ext['recomputed_channel_correlations']) == (804,24)
            and ext['max_rank_error'] < 1.e-12, 'EC correlations')
    out = tank / 'si'
    require(typeset(out / 'risk.csv') == (out / 'tank.tex').read_bytes(), 'supplement table')
    require(digest(REF / 'tank_standalone.tex') == digest(out / 'tank_standalone.tex'), 'standalone wrapper')
    print('TeX table: all six rows reproduced at publication precision')
    for name, n in TABLES.items():
        filename = name + '.csv'
        ref = REF / filename
        new = out / filename
        a, b = read_csv(ref), read_csv(new)
        require(len(a) == len(b) == n, filename)
        error = numeric_check(a,b)
        same = digest(ref) == digest(new)
        require(same or numerical, 'non-identical CSV: ' + filename)
        print(filename, 'rows', n, 'max abs difference', error, 'same SHA-256', same)
    fig = out / 'tank_check.pdf'
    require(fig.stat().st_size > 10000 and fig.read_bytes().startswith(b'%PDF-'), 'invalid plot file')
    same = digest(REF / fig.name) == digest(fig)
    require(same or numerical, 'non-identical PDF: ' + fig.name)
    print('plot SHA-256', digest(fig), 'same SHA-256', same)
    print('PASS:', sum(TABLES.values()), 'aggregate rows;', 'numerical' if numerical else 'byte-exact', 'mode')
    print('Supplement and figure data:', out)


def reproduce(work, args, inputs):
    require(not work.exists() and not work.is_relative_to(ROOT), 'use a NEW --work directory outside this package')
    shutil.copytree(SOURCE, work)
    print('Private working tree:', work, flush=True)
    tank = work / TEAM
    if args.download:
        command(tank.parent, 'get_hydro.py', 'tank')
        verify_source(tank)
        if args.workbook:
            require(digest(args.workbook) == inputs[ZIP], 'manually retrieved ZIP mismatch')
            shutil.copyfile(args.workbook, tank / ZIP)
        command(tank.parent, 'get_hydro.py', 'tank', ZIP)
        command(tank.parent, 'make_inputs.py')
    else:
        cache = args.cache.resolve()
        verify_source(cache)
        verify_files(cache, inputs)
        for name in ['metadata.json', *inputs]:
            (tank / name).parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(cache / name, tank / name)
        command(tank.parent, 'make_inputs.py', '--offline')
    verify_files(tank, inputs)
    for script in ('bounded.py','compare.py','fluid_check.py'):
        command(tank, script)
    if args.numerical:
        command(tank, ROOT / 'portable.py', REF)
    else:
        command(tank, 'instrument.py')
    command(tank, 'readback.py')
    command(tank, 'si_assets.py')
    (tank / 'si' / 'tank.tex').write_bytes(typeset(tank / 'si' / 'risk.csv'))
    shutil.copyfile(REF / 'tank_standalone.tex', tank / 'si' / 'tank_standalone.tex')
    verify_outputs(tank, args.numerical)


def main():
    require(__debug__, 'run without -O')
    cli = argparse.ArgumentParser(description=__doc__)
    actions = cli.add_subparsers(dest='action', required=True)
    verify = actions.add_parser('verify', help='check the release and, optionally, a finished run')
    verify.add_argument('--work', type=Path, help='existing private run directory')
    run = actions.add_parser('reproduce', help='fresh reanalysis; --download or --cache required')
    source = run.add_mutually_exclusive_group(required=True)
    source.add_argument('--download', action='store_true', help='fetch public source for authorised noncommercial use')
    source.add_argument('--cache', type=Path, help='reuse a prior local tank input directory; no network')
    run.add_argument('--workbook', type=Path, help='with --download: reuse verified local workbook ZIP only')
    run.add_argument('--work', type=Path, required=True, help='NEW private work directory outside this package')
    for item in (verify, run):
        item.add_argument('--numerical', action='store_true', help='explicit cross-platform numerical check, not byte equality')
    args = cli.parse_args()
    release = hashes(ROOT / 'SHA256SUMS')
    verify_files(ROOT, release)
    present = {p.relative_to(SOURCE).as_posix() for p in SOURCE.rglob('*') if p.is_file()}
    require(present == {k[4:] for k in release if k.startswith('src/')}, 'unexpected file in src')
    print('Release SHA-256 checks:', len(release), 'files OK', flush=True)
    inputs = hashes(ROOT / 'INPUT_SHA256SUMS')
    if args.action == 'reproduce':
        require(args.download or not args.workbook, '--workbook is only for --download')
        reproduce(args.work.resolve(), args, inputs)
    elif args.work is not None:
        work = args.work.resolve()
        verify_files(work, {k[4:]:v for k,v in release.items() if k.startswith('src/')})
        tank = work / TEAM
        verify_source(tank)
        verify_files(tank, inputs)
        verify_outputs(tank, args.numerical)


if __name__ == '__main__':
    main()
