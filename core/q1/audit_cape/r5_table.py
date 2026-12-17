"""Typeset verified R5 summary values. No raw electrical measurements are emitted."""
from pathlib import Path
import csv,json

HERE=Path(__file__).resolve().parent;OUT=HERE/'r5'
def table():
    checks=json.loads((OUT/'table_verification.json').read_text())
    assert checks['max_abs_error']<1.e-11
    with (OUT/'comparison.csv').open(encoding='utf-8',newline='') as f:
        data=[r for r in csv.DictReader(f) if r['series']=='main']
    assert len(data)==12
    phase={'pre':'Pre-salt','near':'0--2','passage':'3--5','late':r'$\geq 6$'}
    regime={'primary':'Original','score_only':'Rescore','R5':'Refit'}
    values=['B','K','F','M','D','MAE_I','MAE_P','agreement']
    tex=[r'\begin{table*}[t]',r'\centering',r'\caption{Cape Cod sensitivity to a 5\% reciprocity screen.}',
         r'\label{tab:cape-reciprocity}',r'\small',r'\setlength{\tabcolsep}{3.3pt}',
         r'\begin{tabular}{llrrrrrrrr}',r'\hline',
         r'Days & Rule & $B$ & $K$ & $F$ & $M$ & $D$ & $\mathrm{MAE}_I$ & $\mathrm{MAE}_P$ & $C$ \\',
         r'\hline']
    md=['| Days | Rule | B | K | F | M | D | MAE I | MAE P | C |','|---|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for j,r in enumerate(data):
        fields=[phase[r['phase']],regime[r['support']]]+['%.3f'%float(r[key]) for key in values]
        if j and j%3==0:tex.append(r'\hline')
        tex.append(' & '.join(fields)+r' \\')
        fields[0]=fields[0].replace('--','–').replace(r'$\geq 6$','≥6')
        md.append('| '+' | '.join(fields)+' |')
    note=('Original: original fits and scoring keys. Rescore: unchanged original predictions evaluated only on retained test keys. '
          'Refit: the same retained test keys after repeating selection and fitting on the restricted training set. '
          'B, K, F and M are averages of fold-level median absolute errors. For the held-out well pair 1–2 only, '
          'D is half the mean absolute separation of the injection (I) and pumping (P) predictions; '
          'C = (MAE P − MAE I)/(2D), positive for smaller injection error. '
          'Errors and D are in 100-log units. Averages weight files within date and then dates equally; '
          'the ratio C is formed last. The pre-salt contrast is separate. Two flagged monitoring files are excluded.')
    md+=['',note]
    tn=note.replace('1–2','1--2').replace('C = (MAE P − MAE I)/(2D)',r'$C=(\mathrm{MAE}_P-\mathrm{MAE}_I)/(2D)$')
    tex +=[r'\hline',r'\end{tabular}',r'\par\smallskip',r'\begin{minipage}{0.99\textwidth}\footnotesize',
          tn,r'\end{minipage}',r'\end{table*}']
    (OUT/'reciprocity_table.tex').write_text('\n'.join(tex)+'\n',encoding='utf-8')
    (OUT/'reciprocity_table.md').write_text('\n'.join(md)+'\n',encoding='utf-8')
    print('\n'.join(md))
if __name__=='__main__':table()
