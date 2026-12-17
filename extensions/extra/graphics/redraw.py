"""Recreate Figures 5–7 of the print variant using a completed study/q1 tree.

    python -I -B redraw.py <completed-study/q1> <new-directory> [--check]

The verified input files are read only. Only the new directory is written.
With --check, compare all six graphics with the reference hashes as well.
If --check is given an existing directory, verify it without writing.
"""
import argparse
from collections import defaultdict
from datetime import date, datetime
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import os
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory

# Never execute plotting text from an unverified file. All paths are relative
# to the completed study/q1 tree, not to the location of this supplement.
SCRIPTS = {
    'publish/art.py': 'c06b18b498847aabd78c912ceba2a82d32c5617c8fd9440411d4986de889ff03',
    'publish/hydro_figures.py': '3af19a160ee8b7020b2434c0d2aa0206c37fbbf3d21ccc7ba0768f2385031c05',
    'publish/hit_figure.py': 'a719ecda3c5ff6f165341ee2dc15b3abae186d2acbdcc75995c4edf25ab0ffbf',
}
DATA = {
    'external_na/derived/water.csv': 'ef0b4095a509928d4e4a7a8515b5976e3bb737aa2d53690dfd3666c9fc87d266',
    'sampling/electrical/geometry.csv': '9f0037527265ac6da5ce470cbfd6f3c823b46cb27bca57ec1246d46aeaef56cc',
    'sampling/depth/features.csv': 'eccd8cb0d1a34eb5487a37caba836c9077d48e5d6ff26dbaa92dc4a870850724',
    'sampling/water_score/frontier_daily.csv': '5022dfc322b6f408513b853755d3f4674e1c3643be9d5334dc21cbdc725570fb',
    'sampling/water_score/frontier_summary.csv': 'e694c76abcd62d50dfb2e6f62f484abcafd9f8f41f6ab6c2b92c12d87f378db9',
    'sampling/water_score/summary.csv': '30269d81558cdfa906860865ff58c9a5904596c8901d73d51c53c62ca8df7b54',
    'sampling/resolution/scores.csv': 'ab9dc21b0a08becf4d676cc77b1fd60c00849299418cd2380ccaf076f4703dcf',
    'thresholds/reproduced/cape_4_block.csv': 'fb6744417bd3d01fed6b5f188df8770043d1591b7509db4b21e4ac44b70b20a5',
    'thresholds/reproduced/summary.csv': '32fae382a7fd6cd548f804d02a181bb5b155e8a0129208c29803cdbba5ec8f9b',
}
REFERENCE = {
    'Fig05_choices.pdf': '8034c636bda62d3f6c4cbb178c5c354b4adc7e3eb4f819db13eac7160fe45a9a',
    'Fig06_sampling.pdf': 'a98e061c477a546ab2a0270bbb73b40247657b9bba47f016cc46bf86fef71f4c',
    'Fig07_thresholds.pdf': '9f22412188c3b03a8c728e48b3296baeaf0a859feba9ab9164c221d74d1cd2f0',
    'Fig05_choices.png': 'd72f7b2f0de325084e7b7873e8666e9944220cbf8eebba2916c1f1513d89b1c1',
    'Fig06_sampling.png': 'cbd7e5ab80a296788bf482e15a1533c357538cc91fe69ce71ef926b8ef5ace1a',
    'Fig07_thresholds.png': 'd107d86ab0189219198261252162b72dc5fb2af1e715f82ce02820f9585a1d18',
}


def require(test, reason):
    if not test:
        raise ValueError(reason)


def inputs(root):
    sources = {}
    for name, digest in {**SCRIPTS, **DATA}.items():
        file = (root/name).resolve(strict=True)
        require(file.is_relative_to(root), 'external input: '+name)
        payload = file.read_bytes()
        require(sha256(payload).hexdigest() == digest, 'unexpected input hash: '+name)
        if name in SCRIPTS:
            sources[name] = payload.decode('utf-8')
    return sources


def once(source, old, new):
    require(source.count(old) == 1, 'expected one plot site: '+old)
    return source.replace(old, new, 1)


def artwork(hydro, hit):
    # Fig. 5b: the near-edge point must remain visible, and the green ring
    # surrounds, rather than hides, the third original orange diamond.
    hydro = once(hydro, 'c=orange,lw=2.7,zorder=4)', 'c=orange,lw=1.15,zorder=2.6)')
    hydro = once(hydro, "s=64,marker='o',fc='white',ec=teal,lw=1.3,zorder=6",
                 "s=85,marker='o',fc='white',ec=teal,lw=1.12,zorder=4.5")
    hydro = once(hydro, "    b.scatter(*point,s=18,c=teal,marker='o',ec='white',lw=.3,zorder=7)\n", '')
    hydro = once(hydro, 'color=teal,lw=.85,connectionstyle=', 'color=teal,lw=.85,shrinkB=5,connectionstyle=')
    # Fig. 6a: two marker heights differ by less than half a point in print.
    marker = "a.scatter(xx+delta,y,s=20,marker=v,c=c,edgecolors='white',lw=.58,zorder=4)"
    hydro = once(hydro, marker, marker+"""
        if m=='K':
            j=date.index(dt.date(2002,7,27))
            a.annotate(fmt(y[j],2),xy=(xx[j]+delta,y[j]),xytext=(xx[j]+.06,186),
                       color=c,ha='left',va='center',fontsize=7.25,
                       arrowprops=dict(arrowstyle='-',lw=.74,color=c,shrinkA=2,shrinkB=4.5))""")
    # Fig. 7b: show both curves at equality by putting the dashed one on top.
    hit = once(hit, "lw=1.45,color=dark,zorder=2,ls='--'",
               "lw=1.75,color=ink,zorder=4,ls=(0,(2.4,1.4))")
    hit = once(hit, "color=dark,ls='--',label='Best fixed at each cutoff'",
               "color=ink,lw=1.75,ls=(0,(2.4,1.4)),label='Best fixed at each cutoff'")
    return hydro, hit


def cape_curves(read):
    # The saved table contains both schedules and the per-cutoff envelope,
    # not the count cloud for all 78 pairs. Rebuild that cloud in memory.
    c = read('thresholds/reproduced/cape_4_block.csv')
    levels = [Fraction(r['threshold']) for r in c]
    days = [date.fromisoformat(r['target']) for r in read('sampling/water_score/frontier_daily.csv')
            if r['variant'] == 'primary' and r['model'] == 'K']
    ports = [r['channel'] for r in read('sampling/electrical/geometry.csv')]
    values = defaultdict(list)
    for row in read('external_na/derived/water.csv'):
        d = datetime.fromisoformat(row['nominal_datetime']).date()
        for j, port in enumerate(ports):
            if row[port]:
                values[d,j].append(Fraction(row[port]))
    baseline = [median(v for i in range(11,16) for v in values[date(2002,7,i),j]) for j in range(13)]
    rises = [[max(0,median(values[d,j])-baseline[j]) for j in range(13)] for d in days]
    require(len(days)==15 and len(ports)==13 and sorted({v for row in rises for v in row}) == levels,
            'Cape support')
    def survival(x):
        return [Fraction(sum(v > cut for v in x),len(x)) for cut in levels]
    pairs = list(combinations(range(13),2))
    fixed = [survival([max(row[i],row[j]) for row in rises]) for i,j in pairs]
    require(list(map(max,zip(*fixed))) == [Fraction(r['best_common']) for r in c], 'fixed envelope')
    curves = {m:[Fraction(r[m]) for r in c] for m in ('K','Z','persistence')}
    return c,levels,survival(list(map(max,rises))),curves,pairs,[fixed]


def render(root, out, sources):
    # The original art module normally creates directories in the study.
    # Replace that line before evaluating the verified text; no source imports.
    art = once(sources['publish/art.py'],
               'for target in (OUT,PREV,DATA):target.mkdir(parents=True,exist_ok=True)',
               'OUT,PREV,DATA = destination,destination,destination')
    hydro, hit = artwork(sources['publish/hydro_figures.py'],sources['publish/hit_figure.py'])
    hydro = once(hydro, 'from art import *', '')
    # Keep the plotter and all its checks, replacing only the upstream table load.
    hit = 'def make():\n    c,s,cap,ad,pairs,com = verified\n' + hit[hit.index('    n=15\n'):]
    scope = dict(__name__='print_artwork', __file__=str(root/'publish/art.py'), destination=out)
    exec(compile(art,'publish/art.py','exec'),scope)
    require(scope['ROOT'] == root and scope['OUT'] == scope['PREV'] == out, 'output routing')
    exec(compile(hydro,'publish/hydro_figures.py','exec'),scope)
    scope['hull']()
    scope['outcomes']()
    scope.update(F=Fraction, T=root/'thresholds', verified=cape_curves(scope['read']),
                 integral=lambda y,x:sum(v*(b-a) for v,a,b in zip(y,x,x[1:])))
    exec(compile(hit,'publish/hit_figure.py','exec'),scope)
    scope['make']()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study',type=Path,help='completed study/q1 directory')
    parser.add_argument('output',type=Path,help='new directory outside the study')
    parser.add_argument('--check',action='store_true',help='check reference hashes; existing output is read only')
    args = parser.parse_args()
    root = args.study.resolve(strict=True)
    out = args.output.resolve()
    require(root.is_dir() and not out.is_relative_to(root), 'choose output outside the completed study')
    sources = inputs(root)
    new = not out.exists()
    if new:
        out.mkdir(parents=True,exist_ok=False)
        os.environ['SOURCE_DATE_EPOCH'] = '1797379200'
        sys.dont_write_bytecode = True
        with TemporaryDirectory(prefix='mpl-',dir=out) as cache:
            os.environ['MPLCONFIGDIR'] = cache
            render(root,out,sources)
        require(inputs(root) == sources, 'study inputs changed')
    else:
        require(args.check and out.is_dir(), 'existing output: use a new directory or verify via --check')
    lines = []
    for name, expected in REFERENCE.items():
        path = out/name
        require(path.resolve(strict=True).parent == out, 'external figure: '+name)
        content = path.read_bytes()
        require(content.startswith(b'%PDF-' if name.endswith('.pdf') else b'\x89PNG\r\n\x1a\n'), name)
        actual = sha256(content).hexdigest()
        lines.append(f'{actual}  {name}\n')
        print(lines[-1],end='')
        if args.check:
            require(actual == expected, 'reference mismatch: '+name)
    manifest = ''.join(lines).encode('ascii')
    if new:
        (out/'SHA256SUMS').write_bytes(manifest)
    elif (out/'SHA256SUMS').exists():
        require((out/'SHA256SUMS').read_bytes() == manifest, 'manifest mismatch')
    print('PASS: 6/6 reference graphics match.' if args.check else 'Rendered 3 PDFs and 3 PNGs.')


if __name__ == '__main__':
    try:
        main()
    except (OSError,ValueError) as exc:
        sys.exit('redraw: '+str(exc))
