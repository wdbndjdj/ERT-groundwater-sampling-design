"""Offline timing analysis for a completed Cape Cod core replay. See README.md."""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys
from datetime import date
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
STEPS = ('choose', 'freeze', 'score', 'verify_from_water', 'verify_from_aggregates')
PRIVATE = {'main/choices.csv', 'main/choices.json', 'main/summary.csv', 'main/audit.json',
           'independent_choices.json', 'verification.json', 'independent.json'}


def require(ok, description):
    if not ok:
        raise ValueError(description)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p):
    return json.loads(p.read_bytes())


def save(p, obj):
    with p.open('x', encoding='utf-8', newline='\n') as f:
        json.dump(obj, f, indent=2, allow_nan=False)
        f.write('\n')
    require(load(p) == obj, 'Receipt write')


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, strict=True))


def files(root):
    result = set()
    for p in root.rglob('*'):
        require(not p.is_symlink(), 'Unexpected linked item')
        if p.is_file() and '__pycache__' not in p.parts and p.name not in ('.DS_Store', 'Thumbs.db'):
            result.add(p.relative_to(root).as_posix())
    return result


def index(path):
    names = {}
    for row in path.read_text('utf-8').splitlines():
        h, name = row.split('  ', 1)
        require(len(h) == 64 and all(c in '0123456789abcdef' for c in h) and
                name not in names and ':' not in name and '\\' not in name and
                all(k not in ('', '.', '..') for k in name.split('/')), 'Invalid index')
        names[name] = h
    return names


def verify():
    man = ROOT/'MANIFEST.sha256'
    members = index(man)
    require(len(members) == 12 and files(ROOT) == set(members) | {man.name}, 'Package inventory changed')
    for name, h in members.items():
        require(sha(ROOT/name) == h, 'Package SHA-256 mismatch: ' + name)
        if name.endswith('.py'):
            compile((ROOT/name).read_bytes(), name, 'exec')
    require(len(index(ROOT/'study_inputs.sha256')) == 17, 'Study index')
    compare(rows(ROOT/'delay/results/summary.csv'), load(ROOT/'independent/Timing_independent.json'))
    print('PASS package: 12 indexed files, 5 models, 90 numeric fields. MANIFEST.sha256', sha(man), flush=True)
    return sha(man)


def compare(table, exact):
    require(len(table) == 5 and {r['model'] for r in table} == {'K','Z','ZK','F','Smooth'}, 'Models')
    for r in table:
        m = exact['models']['smooth' if r['model'] == 'Smooth' else r['model']]
        expected = {'n_dates': 14, **m['mean_shortfall']}
        for arm in ('previous', 'first'):
            k = m[arm]
            expected[arm+'_minus_current'] = k['comparator_minus_current']
            expected[arm+'_changed'] = k['changed_laws']
            for f, v in zip(('current_lower','equal','current_higher'), k['current_lower_equal_higher'], strict=True):
                expected[arm+'_'+f] = v
            for f, v in zip(('drop1_min','drop1_max'), k['leave_one_out_range'], strict=True):
                expected[arm+'_'+f] = v
        require(len(expected) == 18 and set(expected) == set(r)-{'model'}, 'Columns')
        for key, value in expected.items():
            require(abs(Fraction(r[key])-Fraction(value)) <= Fraction(1, 10**9), 'Summary mismatch: '+key)


def assignments(out):
    records = rows(out/'main/choices.csv')
    lookup = {(d, m, a): (t, s, pairs) for d, t, m, a, s, pairs in load(out/'independent_choices.json')['assignments']}
    require(len(lookup) == len(records) == 210, 'Choice count')
    for r in records:
        d = r['decision']
        t, s, pairs = lookup.pop((d, r['model'], r['arm']))
        require((t, s, pairs) == (r['target'], r['source'], json.loads(r['pairs'])) and
                len(pairs) == int(r['n_pairs']) and int(r['age_days']) ==
                (date.fromisoformat(d)-date.fromisoformat(s)).days, 'Choice mismatch')
    require(not lookup, 'Incomplete assignment coverage')


def check(out, manifest):
    done = load(out/'COMPLETE.json')
    require(done['manifest_sha256'] == manifest and done['steps'] == dict.fromkeys(STEPS, 0), 'Run receipt')
    require(files(out) == PRIVATE | {'COMPLETE.json'} and
            done['outputs'] == {k: sha(out/k) for k in PRIVATE}, 'Saved run inventory or hashes changed')
    main = out/'main'
    lock, audit = load(main/'choices.json'), load(main/'audit.json')
    exact, water = load(out/'independent.json'), load(out/'verification.json')
    require(sha(main/'summary.csv') == sha(ROOT/'delay/results/summary.csv') ==
            water['summary_sha256'] == audit['summary_sha256'], 'Reference CSV')
    require(sha(main/'choices.csv') == lock['choices_sha256'] and sha(main/'choices.json') ==
            audit['electrical_seal_sha256'] and lock['script_sha256'] == sha(ROOT/'delay/delay.py'), 'Main seal')
    require(exact == load(ROOT/'independent/Timing_independent.json') and
            exact['choice_seal_sha256'] == sha(out/'independent_choices.json'), 'Independent result')
    require(water['status'] == 'PASS' and water['verified_assignments'] == 210 and
            water['verified_numeric_fields'] == 90 and audit['daily_matches'] == 70 and
            audit['alignment_matches'] == 10, 'Cross-checks')
    require({**lock['electrical_inputs'], **audit['score_inputs'], **water['input_sha256'],
             'external_na/water_analysis/daily.csv': exact['water_aggregate_sha256']} ==
            index(ROOT/'study_inputs.sha256'), 'Study fingerprints')
    assignments(out)
    compare(rows(main/'summary.csv'), exact)
    print('PASS saved run: 210 assignments, 90 numeric fields, 70 current scores and 10 alignment means')


def run(q1, out, manifest):
    require((q1/'sampling/electrical/lock.json').is_file(), 'Supply the completed study/q1 directory')
    require(not out.exists() and not out.is_relative_to(ROOT) and not out.is_relative_to(q1.parent),
            'Choose a new private output outside the package and study tree')
    out.mkdir(parents=True, exist_ok=False)
    main = out/'main'
    seal = out/'independent_choices.json'
    steps = {}
    def call(step, script, *args, receipt=None):
        p = subprocess.run([sys.executable, '-B', '-X', 'utf8', str(ROOT/script), '--q1', str(q1), *map(str,args)],
                           cwd=ROOT, env=dict(os.environ, PYTHONDONTWRITEBYTECODE='1'),
                           capture_output=True, encoding='utf-8')
        require(p.returncode == 0, step + ' failed: ' + p.stderr)
        if receipt:
            save(out/receipt, json.loads(p.stdout))
        steps[step] = p.returncode
        print('PASS', step, flush=True)
    # Both electrical seals are produced before examining any private outcome files.
    call('choose', 'delay/delay.py', '--out', main, '--stage', 'choose')
    call('freeze', 'independent/freeze_choices.py', '--seal', seal)
    assignments(out)
    inputs = index(ROOT/'study_inputs.sha256')
    for name, h in inputs.items():
        require(sha(q1/name) == h, 'Study input mismatch: ' + name)
    print('PASS 17 core input fingerprints and 210 matching assignments', flush=True)
    call('score', 'delay/delay.py', '--out', main, '--stage', 'score')
    call('verify_from_water', 'delay/verify.py', '--out', main, receipt='verification.json')
    call('verify_from_aggregates', 'independent/check_timing.py', '--seal', seal, receipt='independent.json')
    require(all(sha(q1/name) == h for name,h in inputs.items()) and verify() == manifest, 'Input changed')
    import numpy
    save(out/'COMPLETE.json', dict(manifest_sha256=manifest, steps=steps,
         versions=dict(python=sys.version.split()[0], numpy=numpy.__version__),
         outputs={k:sha(out/k) for k in sorted(PRIVATE)}))
    check(out, manifest)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action', required=True)
    sub.add_parser('verify', help='Check the public files without study inputs')
    full = sub.add_parser('run', help='Recompute, compare and seal a new private run')
    full.add_argument('--q1', '--study', type=Path, required=True)
    full.add_argument('--out', type=Path, required=True)
    saved = sub.add_parser('check', help='Check a saved private run without study inputs')
    saved.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    manifest = verify()
    if args.action == 'run':
        run(args.q1.resolve(), args.out.resolve(), manifest)
    elif args.action == 'check':
        check(args.out.resolve(), manifest)
