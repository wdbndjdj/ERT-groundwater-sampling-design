"""Derived statistics and original supplementary graphic; no station readings exported."""
from __future__ import annotations
import csv
import json
import os
import sys
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
from matplotlib.lines import Line2D
from bounded import HERE, putcsv, check, sha

OUT=HERE/'si'
SOURCES={'nominal_148':HERE/'comparison','excluded_148':HERE/'acquisition'/'same_keys','excluded_152':HERE/'acquisition'/'new_support'}
TEAL='#006D77'
RUST='#B34520'
SLATE='#42576A'
INK='#172C3C'
GRID='#DBE3E7'
SOFT='#EAF3F3'


def get(path):
    with path.open('r',encoding='utf8',newline='') as f:return list(csv.DictReader(f))


def tables():
    summary=[];controls=[];heterogeneity=[];fluid=[];timeline=[]
    for run,base in SOURCES.items():
        def collect(src,dest,condition):
            for row in get(src):
                if condition(row): dest.append(dict(run=run,**row))
        collect(base/'decomposition.csv',summary,lambda r:True)
        collect(base/'periods.csv',controls,lambda r:True)
        collect(base/'lines.csv',heterogeneity,lambda r:r['setting'] in ['main','A_to_cross'])
        collect(base/'bins.csv',timeline,lambda r:r['setting']=='main')
        fp=HERE/'fluid' if run=='nominal_148' else base
        collect(fp/'spatial_summary.csv',fluid,lambda r:True)
    for name,records in [('risk',summary),('controls',controls),('held_lines',heterogeneity),('spatial_ec',fluid),('timeline',timeline)]:
        putcsv(OUT/(name+'.csv'),records)
    nested=[]
    for label,root in [('nominal',HERE/'fluid'),('excluded',HERE/'acquisition'/'fluid')]:
        for r in get(root/'embedded_channels.csv'):
            nested.append(dict(run=label,well=r['well'],depth_m=r['depth_m'],pairs=r['pairs'],rho=r['rho']))
    putcsv(OUT/'embedded_ec.csv',nested)
    return summary,controls,heterogeneity,fluid,timeline,nested


def graphic(data):
    summary,controls,lines,_,timeline,nested=data
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7.4,'axes.labelsize':7.4,
        'axes.labelcolor':INK,'axes.edgecolor':SLATE,'xtick.color':INK,'ytick.color':INK,
        'axes.linewidth':.65,'xtick.major.width':.65,'ytick.major.width':.65,
        'xtick.major.size':2.6,'ytick.major.size':2.6,'text.color':INK,'legend.fontsize':6.5,
        'legend.frameon':False,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
        'svg.hashsalt':'CESEP-statistics','savefig.facecolor':'white'})
    fig,axes=plt.subplots(2,2,figsize=(7.35,5.05),gridspec_kw={'width_ratios':[1.08,1]})
    fig.subplots_adjust(left=.084,right=.978,bottom=.10,top=.923,wspace=.37,hspace=.51)
    a,b,c,d=axes.ravel()
    for panel,name,heading in zip(axes.ravel(),'abcd',[
        'Effect of scan identity on error','Fixed-triplet gain across analyses',
        'Transfer to individual lines','Embedded response vs fluid EC']):
        panel.set_title(f'({name})  {heading}',loc='left',fontsize=8.4,fontweight='bold',pad=7,color=INK)
        panel.spines[['top','right']].set_visible(False)
        panel.set_axisbelow(True)
    # (a) All 25 windows on a common key set. A log axis accommodates the corrupted bin.
    batches={r:[float(x['mdae']) for x in timeline if x['run']==r and x['model']=='B' and int(x['bin'])>0]
             for r in SOURCES}
    x=np.arange(6,300,12)
    a.axvspan(0,72,color=SOFT,zorder=-4)
    a.grid(axis='y',color=GRID,lw=.5)
    a.set_yscale('log')
    a.set_ylim(1.,185.)
    a.set_xlim(0,300)
    a.yaxis.set_major_locator(FixedLocator([1,3,10,30,100]))
    a.yaxis.set_major_formatter(FixedFormatter(['1','3','10','30','100']))
    a.yaxis.set_minor_locator(NullLocator())
    a.plot(x,batches['nominal_148'],label='Nominal',color=RUST,marker='o',ms=3.8,mfc='white',lw=.95)
    a.plot(x,batches['excluded_148'],label='Exclusion, same keys',color=TEAL,marker='.',ms=3.4,lw=1.05)
    a.axvline(72,lw=.8,ls=(0,(3,2)),color=SLATE)
    a.set_xticks([0,48,96,144,192,240,288])
    a.set_xlabel('Hours from injection start')
    a.set_ylabel('Background MdAE (100 ln units)')
    a.text(81,99,'101.6',fontsize=6.9,color=RUST,va='center')
    a.text(7,1.27,'Injection',fontsize=6.7,color=TEAL)
    a.legend(loc='upper right',bbox_to_anchor=(1.03,1.02),handlelength=1.35,labelspacing=.5)
    # (b) Since zero means no gain, distinguish both reference denominators explicitly.
    points={(r['run'],r['phase']):r for r in summary if r['setting']=='main'}
    yy=np.asarray([5.4,4.4,3.4,2.,1.,0.])
    scenarios=[(v,g) for g in ['on','off_all'] for v in SOURCES]
    b.axvline(0,color=SLATE,lw=.75,ls='--')
    b.grid(axis='x',lw=.5,color=GRID)
    for dy,col,marker,key,name in [(.115,TEAL,'o','total_BK_in_B_pct','vs B'),(-.115,RUST,'s','direct_K_vs_F_pct','vs F')]:
        xx=[float(points[k][key]) for k in scenarios]
        b.scatter(xx,yy+dy,color=col,s=15,marker=marker,label=name,zorder=5,linewidth=.3)
    b.set_yticks(yy,['Nominal 148','Same 148','Updated 152']*2)
    b.set_ylim(-.55,6.08)
    b.set_xticks([-3,-2,-1,0,1])
    b.set_xlim(-3.2,2.05)
    b.axhline(2.69,color=GRID,lw=.65)
    b.text(-3.08,5.71,'Injection',ha='left',va='center',color=SLATE,fontsize=6.7)
    b.text(.23,2.08,'Washout',ha='left',va='center',color=SLATE,fontsize=6.7)
    b.set_xlabel('Error reduction by K (%)')
    b.legend(loc='lower right',borderaxespad=.15,ncol=2,handletextpad=.2,columnspacing=.8,handlelength=1.1)
    # (c) Relative loss contrast in the updated support analysis. All four lines shown.
    vals={(r['phase'],r['test'],r['model']):float(r['mdae']) for r in lines
          if r['run']=='excluded_152' and r['setting']=='main'}
    c.axhline(0,color=SLATE,ls='--',lw=.7);c.grid(axis='y',color=GRID,lw=.5)
    xx=np.arange(4)
    for name,ph,color,marker,dx in [('Injection','on',TEAL,'o',-.075),('Washout','off_all',RUST,'s',.075)]:
        gains=[100*(1-vals[ph,k,'K']/vals[ph,k,'F']) for k in 'ABCD']
        c.vlines(xx+dx,0,gains,lw=.95,color=color,alpha=.8)
        c.scatter(xx+dx,gains,color=color,s=17,marker=marker,label=name,linewidth=.4,zorder=5)
    c.set_xticks(xx,['A','B','C','D'])
    c.set_xlim(-.55,3.55)
    c.set_ylim(-11.7,3.45)
    c.set_yticks([-10,-8,-6,-4,-2,0,2])
    c.set_ylabel('K vs F error reduction (%)')
    c.set_xlabel('Held-out line (A parallel to flow)')
    c.legend(loc='lower left',handletextpad=.35,handlelength=1.15)
    # (d) Direct temporal rank correlation at six well locations, both depths.
    wells=['W3','W14','W20','W19','W25','W36']
    nd={(r['well'],float(r['depth_m'])):float(r['rho']) for r in nested if r['run']=='excluded'}
    med=float(np.median(list(nd.values())))
    d.axhline(med,color=SLATE,ls='--',lw=.8)
    d.set_xticks(np.arange(6),wells)
    d.set_ylim(0,1.0)
    d.set_xlim(-.5,5.5)
    d.grid(axis='y',color=GRID,lw=.5)
    for depth,color,marker,dx in [(.16,TEAL,'o',-.095),(.26,RUST,'s',.095)]:
        y=[nd[w,depth] for w in wells]
        d.scatter(np.arange(6)+dx,y,color=color,s=17,marker=marker,label=f'{int(depth*100)} cm',linewidth=.4,zorder=5)
    d.set_xlabel('Well')
    d.set_ylabel('Temporal Spearman ρ')
    d.annotate(f'Median {med:.3f}',xy=(4.52,med),xytext=(4.52,.60),
               ha='center',va='center',fontsize=6.7,color=SLATE,
               arrowprops={'arrowstyle':'-','lw':.65,'color':SLATE,'shrinkA':1,'shrinkB':1})
    d.legend(loc='lower right',ncol=2,handletextpad=.25,columnspacing=.9,handlelength=1.25)
    for ext in ['pdf','svg','png']:
        kw={'dpi':360} if ext=='png' else {'metadata':{'Date':None}} if ext=='svg' else {'metadata':{'CreationDate':None,'ModDate':None}}
        fig.savefig(OUT/('tank_check.'+ext),**kw)
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    data=tables()
    graphic(data)
    for p in sorted(OUT.iterdir()):
        if p.is_file(): print(p.name,p.stat().st_size,sha(p))


if __name__=='__main__':main()

