"""Replay the two Cape probe checks and verify them without importing OpenCL."""
from pathlib import Path
import argparse
import hashlib
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
WORK = HERE.parents[1]


def preflight():
    """Report all absent or changed companion sources before writing output."""
    missing, changed = [], []
    for line in (HERE / 'COMPANION.sha256').read_text(encoding='utf8').splitlines():
        digest, name = line.split('  ', 1)
        path = WORK / name
        if not path.is_file():
            missing.append(name)
        else:
            with path.open('rb') as stream:
                if hashlib.file_digest(stream, 'sha256').hexdigest() != digest:
                    changed.append(name)
    if missing or changed:
        raise SystemExit('Companion files absent: ' + ', '.join(missing) +
                         '\nCompanion SHA-256 mismatch: ' + ', '.join(changed))


def run(script, *args):
    subprocess.run([sys.executable, '-B', str(HERE / script), *map(str, args)],
                   cwd=HERE, check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', default='reproduced', help='new folder under decision_gpu')
    args = parser.parse_args()
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', args.out):
        parser.error('choose a single new folder name (letters, digits, _ or -)')
    out = HERE / args.out
    if out.exists() or out.is_symlink():
        parser.error('output already exists; choose another name with --out')
    preflight()
    out.mkdir()
    run('replay.py', '--backend', 'cpu', '--out', out / 'four')
    run('joint.py', '--four-dir', out / 'four', '--out', out / 'joint')
    preflight()
    run('verify.py', '--rerun', out)
    print('PASS CPU reproduction:', args.out)
