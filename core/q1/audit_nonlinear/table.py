"""Render the one-probe SI table from the independently checked matched rows."""
from decimal import Decimal, ROUND_HALF_UP
from support import CASES, check, read, save

LABELS = ('Null', '$I$ weak', '$I$ strong', '$P$ weak', '$P$ strong',
          '$I$ decrease', '$I$ heterog.', '$P$ heterog.', '$x=2$', '$x=4.5$',
          '$x=7$', '$x=9.5$', '$x=12$')

HEAD = r"""\begin{table}[htbp]
\centering
\caption{One ranked probe on the fine grid, independent noise $s=3$
and noise-free targets. $C$ is the percentage selecting the true screen
side (dash: no assigned side). $G_M$, $G_B$ and $G_U$ are the MAEs of
the midpoint, background and uniform probe minus the ranked rule's MAE;
positive values favour ranking. Each entry averages two directions and
128 noise draws, shared across cases. The final five rows give short-body
centres in metres.}
\label{tab:nonlinear-independent}
\footnotesize
\setlength{\tabcolsep}{2.5pt}
\begin{tabular}{@{}lrrrrrrrr@{}}
\hline
 & \multicolumn{4}{c}{Cross-hole} & \multicolumn{4}{c@{}}{Single-hole}\\
Case & $C$ & $G_M$ & $G_B$ & $G_U$ & $C$ & $G_M$ & $G_B$ & $G_U$\\
\hline"""
TAIL = r"""\hline
\end{tabular}
\end{table}
"""


def render(out):
    rows = read(out / 'paired_grid.csv')
    grid = {(r['case'], r['design']): r for r in rows if r['budget']=='1' and
            r['noise']=='independent_3' and r['target']=='exact'}
    check(len(grid) == 26, 'table support')
    lines, data = [HEAD], []
    for i, (case, label) in enumerate(zip(CASES, LABELS, strict=True)):
        if i in (1, 6, 8):
            lines.append(r'\hline')
        entries = [label]
        row = {'case':case}
        for design in ('cross', 'single'):
            source = grid[case, design]
            true = source['fine_frac_true_side']
            pct = str((Decimal(true)*100).quantize(Decimal('0.1'), rounding=ROUND_HALF_UP)) if true else '---'
            entries.append(pct)
            row[design+'_correct_percent'] = pct if true else ''
            for metric in ('mid_minus_choice', 'B_minus_choice', 'uniform_minus_choice'):
                value = float(source['fine_'+metric])
                entries.append('$' + format(value, '.4f') + '$')
                row[design+'_'+metric] = format(value, '.4f')
        data.append(row)
        lines.append(' & '.join(entries) + r' \\')
    save(out / 'si_table.csv', data)
    text = '\n'.join([*lines, TAIL])
    path = out / 'nonlinear_table.tex'
    path.write_text(text, encoding='utf8', newline='\n')
    check(path.read_text(encoding='utf8') == text, 'TeX readback')
