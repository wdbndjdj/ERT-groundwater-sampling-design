"""Numerical sources for two supplementary figures (aggregates only)."""
from pathlib import Path
from statistics import fmean
import csv
import hashlib
import json
import math

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIELD = ROOT / 'decision/field'
SIM = ROOT / 'decision/simulation/fine'
PHASES = ('pre', 'near', 'passage', 'late')
DATES = (1, 3, 3, 9)
DESIGNS = ('cross', 'single')
BUDGETS = ('1', '4', '12', '32', 'all')
BODY_X = (2., 4.5, 7., 9.5, 12.)
SOURCES = {FIELD/'phases.csv': 'Field MAEs and selection proportions, primary variant',
           FIELD/'dates.csv': 'Independent reconstruction of equal-date field averages',
           SIM/'ideal.csv': 'Known-mean Gaussian risks with the fixed sensitivity ranking',
           SIM/'paired.csv': 'Direction-paired fitted selector and test MAEs on the fine grid',
           ROOT/'protocols/06_nonlinear.md': 'Static body centres, generated screens and noise design',
           ROOT/'publish/art.py': 'Palette and typography reference only; not executed'}


def check(condition, *message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def one(rows, **fields):
    hits = [row for row in rows if all(row[k] == str(v) for k, v in fields.items())]
    check(len(hits) == 1, 'expected one source match', fields, len(hits))
    return hits[0]


def write(path, rows):
    with path.open('w', encoding='utf8', newline='') as stream:
        w = csv.DictWriter(stream, fieldnames=rows[0], lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    check(read(path) == [{k:str(v) for k, v in r.items()} for r in rows], 'CSV readback', path)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def manifest():
    return [dict(source=p.relative_to(ROOT).as_posix(), role=description, sha256=digest(p))
            for p, description in SOURCES.items()]


def field():
    phases = read(FIELD / 'phases.csv')
    dates = read(FIELD / 'dates.csv')
    rows = []
    for ph, nd in zip(PHASES, DATES):
        for design in DESIGNS:
            source = dict(variant='primary', phase=ph, design=design)
            for budget in BUDGETS:
                pair = []
                for rule in ('separation', 'uniform'):
                    key = dict(**source, budget=budget, rule=rule)
                    record = one(phases, **key)
                    matches = [r for r in dates if all(r[k] == v for k,v in key.items())]
                    check(int(record['n_units']) == len(matches) == len({r['day'] for r in matches}) == nd,
                          'date support', key)
                    for name in ('MAE_B','MAE_mid','MAE_rule','select_I','select_mid','select_P'):
                        check(abs(fmean(float(x[name]) for x in matches) - float(record[name])) < 1.e-12,
                              'date mean', key, name)
                    pair.append(record)
                ranked, uniform = pair
                B, M, R, U = (float(row[col]) for row,col in
                             ((ranked,'MAE_B'),(ranked,'MAE_mid'),(ranked,'MAE_rule'),(uniform,'MAE_rule')))
                check(abs((M-R)-float(ranked['mid_minus_rule'])) < 1.e-12 and
                      abs((B-R)-float(ranked['B_minus_rule'])) < 1.e-12 and
                      (budget != 'all' or R == U), 'field sign convention', key)
                rows.append(dict(design=design, phase=ph, n_dates=nd, budget=budget, ranked=R,
                                 B=B, midpoint=M, uniform=U, B_gain=B-R, mid_gain=M-R, uniform_gain=U-R,
                                 select_I=ranked['select_I'], select_mid=ranked['select_mid'],
                                 select_P=ranked['select_P']))
    check(len(rows) == 40, 'field support')
    return rows


def nonlinear():
    paired = read(SIM / 'paired.csv')
    ideal = read(SIM / 'ideal.csv')
    cases = []
    bodies = []
    def fitted(case, design):
        row = one(paired, case=case, design=design, noise='independent_3', target='exact', budget='1')
        check(row['n'] == '128', 'simulation count')
        return row
    def gains(selected):
        b,m,r = (fmean(float(row[k]) for row in selected) for k in ('mae_B','mae_mid','mae_choice'))
        check(abs(b-r-fmean(float(row['B_minus_choice']) for row in selected)) < 1e-12 and
              abs(m-r-fmean(float(row['mid_minus_choice']) for row in selected)) < 1e-12, 'gain identity')
        return dict(B=b, midpoint=m, ranked=r, B_gain=b-r, mid_gain=m-r)
    for mode in ('weak','strong'):
        for design in DESIGNS:
            theory = [s for s in ideal if s['mode']==mode and s['design']==design and
                      s['budget']=='1' and float(s['sd'])==3.]
            check(len(theory) == len({s['direction'] for s in theory}) == 2, 'direction count')
            for s in theory:
                expected = .5 * math.erfc(float(s['mean_difference_top']) / (3 * math.sqrt(8)))
                check(abs(expected - float(s['risk_coarse'])) < 1.e-13, 'known-mean formula')
            risks = [float(s['risk_coarse']) for s in theory]
            selected = [fitted(side+'_'+mode, design) for side in ('I','P')]
            fraction = fmean(float(s['frac_true_side']) for s in selected)
            check(all(float(s['frac_tie']) == 0 for s in selected), 'unexpected ties')
            cases.append(dict(screen=mode, design=design, known_correct_pct=100*(1-fmean(risks)),
                              fitted_correct_pct=100*fraction, **gains(selected)))
    protocol = (ROOT/'protocols/06_nonlinear.md').read_text(encoding='utf8')
    check('x=2, 4.5, 7, 9.5, 12 m' in protocol, 'body coordinate order')
    for design in DESIGNS:
        for i,x in enumerate(BODY_X):
            case = 'body_'+str(i)
            selected = fitted(case, design)
            check(selected['frac_true_side'] == '', 'short bodies have no orientation truth')
            bodies.append(dict(case=case, design=design, x_m=x, **gains([selected])))
    check(len(cases) == 4 and len(bodies) == 10, 'simulation panels')
    return cases, bodies
