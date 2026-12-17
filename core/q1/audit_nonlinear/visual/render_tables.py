"""Re-render from the three included aggregate CSVs alone, with no companion data."""
import argparse
import sys
import json
from plot_data import HERE, digest, read, check
from figures import field_figure, nonlinear_figure, matplotlib, np


def numeric(rows):
    # Preserve categorical budget labels (including 'all') exactly.
    categories = {'design', 'budget', 'phase', 'screen', 'case'}
    return [{key:(value if key in categories else float(value)) for key,value in r.items()} for r in rows]


def main(name):
    folder = (HERE / name).resolve()
    check(folder.parent==HERE and not folder.exists(), 'choose a fresh output directory')
    original = HERE / 'final'
    metadata = json.loads((original/'figures.json').read_text(encoding='utf8'))
    for source,sha in metadata['files'].items():
        check(digest(original/source)==sha, 'reference hash',source)
    folder.mkdir()
    for filename in ('field_data.csv','body_data.csv','screen_data.csv','sources.csv'):
        (folder/filename).write_bytes((original/filename).read_bytes())
    field_figure(folder,numeric(read(folder/'field_data.csv')))
    nonlinear_figure(folder,numeric(read(folder/'screen_data.csv')),numeric(read(folder/'body_data.csv')))
    report = dict(python=sys.version.split()[0],matplotlib=matplotlib.__version__,numpy=np.__version__,
                  scripts={f:digest(HERE/f) for f in ('plot_data.py','figures.py','render_tables.py')},
                  files={p.name:digest(p) for p in sorted(folder.iterdir())})
    (folder/'figures.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8',newline='\n')
    print('Byte-identical to the original PDFs:',report['files']==metadata['files'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',default='from_tables')
    main(parser.parse_args().out)
