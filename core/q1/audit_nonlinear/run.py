"""Independent nonlinear checks. Writes only a new child of audit_nonlinear/."""
import argparse
import platform
from support import HERE, check, snapshot, report, geometry, perms, np, sha
import scipy
import forward
import likelihood
import refit
import summaries
import table
import all_fields


def main(path, quick):
    out = (HERE / path).resolve()
    check(out.parent == HERE and not out.exists(), 'choose a new child directory')
    before = snapshot()
    out.mkdir()
    obj = geometry()
    draws = perms(obj)
    mesh = forward.audit(obj, out)
    print('Known means:', likelihood.audit(obj, draws, mesh, out), flush=True)
    print('Independent robust fits:', refit.audit(obj, draws, mesh, out), flush=True)
    print('All summary cells:', summaries.audit(obj, out), flush=True)
    table.render(out)
    if not quick:
        print('Complete response check:', all_fields.all_fields(obj, out), flush=True)
    check(before == snapshot(), 'frozen source change')
    report(out / 'inputs.json', before)
    report(out / 'audit.json', dict(quick=quick, python=platform.python_version(),
         numpy=np.__version__, scipy=scipy.__version__,
         code={p.name:sha(p) for p in sorted(HERE.glob('*.py'))},
         outputs={p.name:sha(p) for p in sorted(out.iterdir()) if p.is_file()}))
    print('PASS', len(before), 'source hashes unchanged;', 'sample' if quick else 'all fields', out.name)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', default='reproduced', help='new child of audit_nonlinear')
    parser.add_argument('--quick', action='store_true',
                        help='skip only the additional 2,470 independent PCG solves')
    args = parser.parse_args()
    main(args.out, args.quick)
