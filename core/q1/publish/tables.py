"""Typeset the editable manuscript tables directly from machine-readable results."""
from pathlib import Path
import csv
R=Path(__file__).resolve().parents[1]
def read(path):
    with (R/path).open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def output(name,lines):
    dest=R/'paper'/'parts'/(name+'.tex')
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text('\n'.join(lines)+'\n',encoding='utf-8',newline='\n');print(dest.name)
def by(rows,**kw):
    r,=[r for r in rows if all(r[k]==v for k,v in kw.items())];return r
def num(x,fmt='.2f'):
    return '$'+format(float(x),fmt)+'$'
def write():
    r=read('publication_data/field_comparison.csv')
    periods={'pre':'Pre-salt','near':'Days 0--2','passage':'Days 3--5','late':'Days 6--18','F1':'First','F2':'Second'}
    l=[r'\begin{table}[!htbp]',r'\centering',
       r'\caption{Prediction errors at electrodes excluded from training. B is the laterally extensive background, F selects a location in training, K uses the reported location, and M averages the ten leading search predictions with fractional weights at reflected ties.}',
       r'\label{tab:risk}',r'\smallskip\small',r'\setlength{\tabcolsep}{3.2pt}',
       r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llrrrrrr@{}}',r'\toprule',
       r' & & \multicolumn{4}{c}{Mean fold MdAE} & \multicolumn{2}{c}{K gain (\%)}\\',
       r'\cmidrule(lr){3-6}\cmidrule(l){7-8}',r'Site & Window & B & F & K & M & vs B & vs F \\',r'\midrule']
    prev=''
    for v in r:
        site=v['site'];t=v['period']
        if site!=prev and prev:l.append(r'\addlinespace[4pt]')
        vals=[site if site!=prev else '',periods.get(t,t)]
        vals+=[num(v[j+'_mdae'],'.4f') for j in ['B','F','K','M']]
        vals+=[num(v[j+'_mdae'],'+.2f') for j in ['total','relative_F']]
        l.append(' & '.join(vals)+r' \\');prev=site
    assert len(r)==13
    l.extend([r'\bottomrule',r'\end{tabular*}',r'\par\smallskip',
       r'\begin{minipage}{\linewidth}\footnotesize Errors are in units of $100\,\Delta\ln|R|$. Each gain is divided by the error of the model named in its column; positive values favour K. Cape Cod means weight dates equally after averaging surveys within dates. These are the common eligibility sets, not the survey-specific sets used to rank depths.\end{minipage}',r'\end{table}'])
    output('table_field',l)
    r=read('sampling/water_score/frontier_summary.csv')
    el=read('sampling/depth/phases.csv')
    f=read('sampling/water_score/signs.csv')
    l=[r'\begin{table}[!htbp]',r'\centering',
       r'\caption{Electrical prediction and two-depth sampling at Cape Cod. Electrical error and water shortfall both favour lower values, but have different units and are scored against different observations.}',
       r'\label{tab:water}',r'\smallskip\small',r'\setlength{\tabcolsep}{3pt}',
       r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrrr@{}}',r'\toprule',
       r' & & & & \multicolumn{4}{c}{Mean shortfall ($\mu\mathrm{S\,cm^{-1}}$)} \\',
       r'\cmidrule(l){5-8}',r'Model & Coeff. & MdAE & Choices & Daily min. & Excess & Fitted & Fixed min. \\',r'\midrule']
    for m,p,fam in [('B',2,'one'),('K',3,'one'),('Z',3,'two'),('ZK',5,'two')]:
        y=by(r,variant='primary',model=m);x=by(el,phase='all',model=m);u=by(f,variant='primary',family=fam)
        assert abs(float(u['best_individual'])-float(y['floor']))<1.e-9
        vals=[m,str(p),num(x['mdae'],'.4f'),u['count']]+[num(y[j]) for j in ('floor','selection','regret')]+[num(u['best_constant'])]
        l.append(' & '.join(vals)+r' \\')
    l.extend([r'\bottomrule',r'\end{tabular*}',r'\par\smallskip',
       r'\begin{minipage}{\linewidth}\footnotesize Coefficients exclude nuisance terms. MdAE is the date-weighted electrical error on held-out borehole pairs in scaled log units. Choices count distributions under exact projection of the rounded interval weights. Daily min.\ allows a different distribution on each date with hindsight. Excess is the fitted shortfall above that minimum, calculated before rounding. Fixed min.\ uses a single distribution from the same class for all dates, also chosen with hindsight. Both minima use uniform completion of ties. All columns refer to 4~m blocks and 15 decision dates.\end{minipage}',r'\end{table}'])
    output('table_water',l)

def third():
    results=read('thresholds/reproduced/summary.csv')
    fields=[('Cape Cod','cape_4_block',
          [('K','K'),('F','F'),('Z','Z'),('ZK','ZK'),('smooth','Smooth'),
           ('feedback4_strict','Two observed, four eligible'),('persistence','Full profile')],'.2f'),
         ('Tank','tank',[('K','K'),('F','F'),('repeat_K','First K'),('repeat_F','First F'),('current_water','Full profile')],'.3f'),
         ('Rifle','rifle',[('own_two','Two observed'),('full_previous','Full profile')],'.5f')]
    lines=[r'\begin{table}[!htbp]',r'\centering',
       r'\caption{What can an updated schedule gain over keeping the same pair? The first comparison values the size of the missed increase. The last three columns allow different ways of valuing detections above a threshold. All static competitors are optimized with hindsight.}',
       r'\label{tab:threshold}',r'\smallskip\small',r'\setlength{\tabcolsep}{3pt}',
       r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llrrrrr@{}}',r'\toprule',
       r' & & \multicolumn{2}{c}{Mean shortfall} & \multicolumn{3}{c}{Largest advantage}\\',
       r'\cmidrule(lr){3-4}\cmidrule(l){5-7}',
       r'Record & Selection rule & Tested & Fixed & One cutoff & $\Gamma$ & $\Gamma_{\rm well}$ \\',r'\midrule']
    def gap(a):return num(a,'.4f') if float(a)>0 else '$0$'

    for g,(title,panel,items,fmt) in enumerate(fields):
        if g:lines.append(r'\addlinespace[5pt]')
        for i,(k,name) in enumerate(items):
            shared=by(results,panel=panel,fixed='common',policy=k)
            flex=by(results,panel=panel,fixed='by_well',policy=k) if g else shared
            assert 0<=float(flex['D'])<=float(shared['D'])<=1
            values=[title if not i else '',name,num(flex['shortfall'],fmt),num(flex['best_fixed_shortfall'],fmt) if not i else '',
                    gap(flex['best_threshold_advantage']),gap(shared['D']),gap(flex['D'])]
            lines.append(' & '.join(values)+r' \\')
    lines.extend([r'\bottomrule',r'\end{tabular*}',r'\par\smallskip',
       r'\begin{minipage}{\linewidth}\footnotesize Shortfall units: $\mu\mathrm{S\,cm^{-1}}$ for Cape Cod specific conductance and tank conductivity; $\mathrm{mmol\,L^{-1}}$ for Rifle bromide. Fixed minimizes mean shortfall separately in each well. One cutoff is the largest difference in exceedance frequency against the best fixed pair per well at that cutoff. $\Gamma$ and $\Gamma_{\rm well}$ permit mixtures of cutoffs, against a common fixed pair or a separate pair at each well. These three columns are dimensionless; zero includes equality. The thresholds and weights are common to all wells of a record, not to different records. Cape Cod uses 4~m blocks. Two observed uses earlier two-depth results; Full profile uses all current depths. First K and First F retain the first distribution at each well.\end{minipage}',r'\end{table}'])
    output('table_threshold',lines)
if __name__=='__main__':write();third()
