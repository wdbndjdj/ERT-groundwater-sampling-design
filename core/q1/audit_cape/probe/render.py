"""Convert already-computed loss contrasts into SI tables; no data fitting."""
from pathlib import Path
import math,json
import pandas as pd
P=Path(__file__).resolve().parent
phases=['pre','near','passage','late']
labels=['Pre-salt','0--2','3--5',r'$\geq6$']
budget=['1','4','12','32','all']
regime={'primary':'Original','R5':'5\\%'}
designs={'cross':'Halves','single':'Holes','band':'Bands'}
order={'shallow_to_deep':'S to D','deep_to_shallow':'D to S','west_to_east':'1 to 2','east_to_west':'2 to 1',
       '07_12':'7--12','13_18':'13--18','19_24':'19--24','25_30':'25--30'}
def fmt(x):
    return 'N/A' if not math.isfinite(x) else '$%+.4f$'%x
def md(s):
    return s.replace(r'$\geq6$','≥6').replace('--','–').replace(r'\%','%').replace('$','')
def emit(name,caption,head,styles,rows,note):
    tex=[r'\begin{table*}[htbp]',r'\centering\small',r'\caption{'+caption+'}',r'\label{tab:cape-'+name.replace('_','-')+'}',
         r'\setlength{\tabcolsep}{3pt}',r'\begin{tabular}{'+styles+'}',r'\hline',' & '.join(head)+r' \\',r'\hline']
    pretty=['### '+md(caption),'','| '+' | '.join(head)+' |','|'+'|'.join('---:' if x=='r' else '---' for x in styles)+'|']
    assert len(head)==len(styles)
    for row in rows:
        if row is None:tex.append(r'\hline');continue
        assert len(row)==len(styles)
        tex.append(' & '.join(row)+r' \\')
        pretty.append('| '+' | '.join(map(md,row))+' |')
    tex.extend([r'\hline',r'\end{tabular}\par\smallskip',r'\begin{minipage}{.98\textwidth}\footnotesize',note,
                r'\end{minipage}',r'\end{table*}'])
    (P/(name+'.tex')).write_text('\n'.join(tex)+'\n',encoding='utf8')
    (P/(name+'.md')).write_text('\n'.join(pretty+['',md(note)])+'\n',encoding='utf8')
def main():
    a=pd.read_csv(P/'phases.csv');d=pd.read_csv(P/'direction_phases.csv')
    t=pd.read_csv(P/'tie_summary.csv')
    s=pd.read_csv(P/'splits.csv').query('flag==0').copy()
    s['period']=s.phase.eq('pre').map({True:'pre',False:'monitoring'})
    q=s[['variant','period','direction','nprobe','ntest']].drop_duplicates().set_index(['variant','period','direction'])
    assert q.index.is_unique and len(s.query('variant=="primary"'))==31*8
    def lookup(x,idx):
        v=x[x.rule=='separation'].set_index(idx)
        z=x[x.rule=='uniform'].set_index(idx)
        assert v.index.is_unique and z.index.is_unique
        v['uniform_minus_rule']=z.MAE_rule-v.MAE_rule
        assert (v.mid_minus_rule.isna()==v.available.eq(0)).all()
        return v
    keys=['variant','design','phase','budget']
    pa=lookup(a,keys);pdirection=lookup(d,['variant','direction','phase','budget'])
    tie=t.set_index(keys)
    assert abs(tie.gain_low-pa.mid_minus_rule).max()<1e-10
    af=[]
    for v in regime:
        for k in designs:
            for p,l in zip(phases,labels):
                a1=pa.loc[v,k,p,'1']
                af.append([regime[v],designs[k],l]+[fmt(pa.loc[(v,k,p,b),'mid_minus_rule']) for b in budget]+
                          [fmt(a1.uniform_minus_rule),fmt(a1.B_minus_rule)])
            af.append(None)
    standard=('Entries are test MAE of the predictive midpoint minus that of the selected prediction (100-log units); '
              'positive values favour selection. One probe is one paired geometry, not one raw reading. ')
    note=(standard+'The last two columns instead compare the one-probe decision with a uniform one-probe draw (U) or the no-local prediction (B), '
          'using the same sign convention. Halves: split at 18/19 m. Holes: transfer between single wells. '
          'Bands: four six-level probe intervals. The 5\\% screen entails refitting and reranking. '
          'We averaged directions equally, then files within dates and dates within periods; two flagged files were omitted. '
          'N/A means at least one direction could not supply the requested budget. All uses each available pool in full.')
    emit('probe_budget','Transfer by probe budget and reciprocal screen.',
         ['Keys','Split','Days','1','4','12','32','All','U (1)','B (1)'],'lllrrrrrrr',af[:-1],note)
    tf=[]
    for v in regime:
        for k in ['cross','band']:
            for p,l in zip(phases,labels):
                z=tie.loc[v,k,p,'1']
                tf.append([regime[v],designs[k],l]+[fmt(z[j]) for j in ['gain_low','gain_high','gain_average']])
            tf.append(None)
    emit('probe_ties','Sensitivity of one-probe transfer to tied geometric rankings.',
          ['Keys','Split','Days','Lower key','Higher key','Mean'],'lllrrr',tf[:-1],
          standard+'Lower key is the original convention. Mean averages the losses of all tied choices, not their predictions. '
          'The two half-depth directions and the four band directions are averaged separately. '
          'Three of four bands have a tied maximum. The single-well directions have no ties at rank one. '
          'The 5\\% screen is a refit on restricted support. These contrasts are sensitivity checks, not independent samples.')
    for v in regime:
        e=[]
        for direction,title in order.items():
            for p,l in zip(phases,labels):
                n=q.loc[v,'pre' if p=='pre' else 'monitoring',direction]
                line=[regime[v],title,l,str(n.nprobe),str(n.ntest)]
                for b in budget:
                    r=pdirection.loc[v,direction,p,b]
                    assert r.available==int(b=='all' or int(b)<=n.nprobe)
                    line.append(fmt(r.mid_minus_rule))
                e.append(line)
            e.append(None)
        emit('probe_'+v.lower(),'Directed transfer by budget: '+('original support.' if v=='primary' else '5\\% reciprocal screen.'),
             ['Keys','Probe','Days','Pool','Test','1','4','12','32','All'],'lllrrrrrrr',e[:-1],standard+
             'Pool and Test count eligible selector and test geometries per file. S and D denote the cross-hole blocks 7--18 and 19--30 m; '
             '1 and 2 denote single-hole transfers. For a six-level probe band (metres), each test geometry uses only electrodes outside that band and may span several remaining bands. '
             'Bands have overlapping test sets. N/A: budget exceeds the pool. All uses the full pool. Files are averaged within dates, then dates equally.')
    print('Validated: 24 pooled, 16 tie and 64 directed rows; no new scores fitted.')
if __name__=='__main__':main()
