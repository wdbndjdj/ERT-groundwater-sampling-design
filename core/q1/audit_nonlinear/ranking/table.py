"""Rebuild or check the insertable layer-control table (standard library only)."""
import argparse
from pathlib import Path
from verify import HERE, verify, check

HEAD=r"""\begin{table}[htbp]
\centering
\caption{Noiseless electrical layer control. Electrical errors use
$100\,\Delta\ln|R|$; shortfall uses $100\,\Delta\ln\sigma$.
Hit is the probability that at least one of two selected ports is in
the peak layer. Relative shortfall is the mean of the 30 case-wise
fractions of the true peak. Tied selections are averaged.}
\label{tab:electrical-layer-control}
\footnotesize
\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}lrrrrrr@{}}
\hline
Rule & MdAE & MAE & P90 & Hit (\%) & Shortfall & Relative (\%) \\
\hline"""
NAMES={'B':'$B$','K':'$K$','Z':'$Z$','ZK':'$ZK$','static_z1':'Fixed upper',
       'static_z2':'Fixed lower','uniform':'Uniform pair','fixed':'Best fixed (hindsight)'}


def table(data):
    overall={r['policy']:r for r in data['summary'] if r['group']=='all'}
    best=[r for r in data['fixed_pairs'] if r['hindsight_min_gap']=='1']
    check(len(best)==4 and best==[r for r in data['fixed_pairs'] if r['hindsight_min_gap_ratio']=='1'],
          'same four optima')
    overall['fixed']=best[0]
    lines=[HEAD]
    for key,label in NAMES.items():
        if key in ('static_z1','fixed'):
            lines.append(r'\hline')
        row=overall[key]
        vals=[label]
        for col in ('mdae','mae','p90'):
            vals.append(format(float(row[col]),'.4f') if row.get(col) else '---')
        vals.extend([format(float(row['hit'])*100,'.1f'),format(float(row['gap']),'.3f'),
                     format(float(row['gap_ratio'])*100,'.1f')])
        lines.append(' & '.join(vals)+r' \\')
    return '\n'.join([*lines,r'\hline',r'\end{tabular}',r'\end{table}',''])


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--results',default='results')
    cli.add_argument('--out',help='new .tex file in this directory; without this option check the SI')
    args=cli.parse_args()
    d=(HERE/args.results).resolve()
    check(d.parent==HERE,'results location')
    raw=table(verify(d)).encode('utf8')
    ref=HERE/'si/layers_table.tex'
    if args.out:
        p=(HERE/args.out).resolve()
        check(p.parent in (HERE,HERE/'si') and p.suffix=='.tex','destination')
        p.parent.mkdir(exist_ok=True)
        with p.open('xb') as f:
            f.write(raw)
        check(p.read_bytes()==raw,'readback')
    else:
        check(ref.read_bytes()==raw,'SI table')
    print('PASS eight layer-control table rows')
