"""Shared vector artwork settings; no outside images or map tiles."""
from __future__ import annotations
from pathlib import Path
import math,os,sys,csv,datetime as dt,json,hashlib,collections
ROOT=Path(__file__).resolve().parents[1]
OLD=ROOT.parent/'ert_stage2'
PAPER=ROOT/'paper'
OUT=PAPER/'figures'
BUILD=ROOT/'build'
PREV=BUILD/'preview'
DATA=ROOT/'publication_data'
for target in (OUT,PREV,DATA):target.mkdir(parents=True,exist_ok=True)
os.environ.setdefault('SOURCE_DATE_EPOCH','1797379200')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator,FuncFormatter
from matplotlib.lines import Line2D as Key
from matplotlib.patches import Rectangle,Circle,Patch
from matplotlib import transforms
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec
from matplotlib import font_manager as fm
from scipy.special import ndtr
def read(file):
    with (ROOT/file).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def table(file,rows):
    with (DATA/file).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
def criteria(data,**kw):return [r for r in data if all(r[k]==str(v) for k,v in kw.items())]
def one(data,**kw):
    rows=criteria(data,**kw)
    if len(rows)!=1:raise ValueError(f'{kw}: {len(rows)} matches')
    return rows[0]
def pairs(rows,x='x_m',y='y_m'):return np.array([(float(r[x]),float(r[y])) for r in rows]).T
def col(rows,key):return np.array([float(r[key]) for r in rows])
def pp(x,dec=1):
    return f'{x:+.{dec}f}'.replace('-',chr(8722))
def fmt(x,dec=2):
    return f'{x:.{dec}f}'.replace('-',chr(8722))
def openfig(w=180,h=93):
    return plt.figure(figsize=(w/25.4,h/25.4),facecolor='white',layout=None)
def save(fig,fn):
    fig.savefig(OUT/(fn+'.pdf'),metadata=dict(Author='Hanlin Wu',Title=fn.replace('_',' '),Creator='Matplotlib'),facecolor='white')
    fig.savefig(PREV/(fn+'.png'),dpi=172,facecolor='white')
    plt.close(fig);print(fn,flush=True)
ink='#172E3B';dark='#3C5362';slate='#687B88';ghost='#ACBAC1';grid='#DCE4E7'
blue='#28649C';teal='#007967';orange='#BF521E';purple='#6E4884';olive='#8D6D0D';light='#EFF5F7'
plt.rcParams.update({'pdf.fonttype':42,'ps.fonttype':42,'font.family':'DejaVu Sans',
    'font.size':8.1,'axes.labelsize':8.0,'legend.fontsize':7.4,'xtick.labelsize':7.2,'ytick.labelsize':7.2,
    'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':slate,'ytick.color':dark,'xtick.color':dark,
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'lines.linewidth':1.25,
    'axes.axisbelow':True,'legend.frameon':False,'mathtext.fontset':'dejavusans','savefig.pad_inches':0,
    'ytick.major.width':.55,'xtick.major.width':.55,'ytick.major.size':2.5,'xtick.major.size':2.5,
    'grid.color':grid,'grid.linewidth':.5,'grid.linestyle':'-','legend.borderpad':.1,'figure.dpi':130,
    'legend.handletextpad':.5,'legend.columnspacing':1.25,'legend.labelspacing':.44,'axes.labelpad':4,
    'pdf.compression':6,'svg.hashsalt':'contact-holdout-1','path.simplify':False})
def head(ax,letter,title,y=1.06,x=0.,size=8.7):
    ax.text(x,y,'('+letter+')  '+title,transform=ax.transAxes,va='bottom',ha='left',weight='bold',fontsize=size,color=ink,clip_on=False)
def symbol(label,c=teal,m='o',s=4.6,line='none',face=None):
    return Key([],[],marker=m,ms=s,mfc=face or c,mec=c,mew=.95,color=c,ls=line,lw=1.3,label=label)
def legend(ax,handles,x=.0,y=1.,n=1,**opts):
    return ax.legend(handles=handles,ncols=n,loc='upper left',bbox_to_anchor=(x,y),borderaxespad=0.,**opts)
def aformat(ax,scale='y',zero=True):
    ax.grid(axis=scale)
    if zero:
        (ax.axhline if scale=='y' else ax.axvline)(0,color=slate,lw=.8,zorder=1)
def months(t):return dt.date.fromisoformat(t)
CA=Path('cape/orbits/fixed_primary_1.25_nested')
PHASES=['pre','near','passage','late']
TIMES=['t03','t04','t05','t09','t10','t11','t12']
def results():
    all_rows=[]
    for site,src,episodes,filter_ in [
        ('Maryland',read('challenge/full/means.csv'),TIMES,dict(population='intersection')),
        ('Cape Cod',read(CA/'phases.csv'),PHASES,dict(series='main')),
        ('Farum',read('farum_test/results/means.csv'),['F1','F2'],dict(variant='main'))]:
        for t in episodes:
            rows=criteria(src,**filter_,**{{'Maryland':'epoch','Cape Cod':'phase','Farum':'event'}[site]:t})
            out=dict(site=site,period=t)
            for k in ('B','F','K','M'):
                m=k if site!='Farum' or k!='K' else ('L1D1' if t=='F1' else 'L2D2')
                r=one(rows,model=m)
                for metric in ('mdae','mae','p90'):out[k+'_'+metric]=float(r[metric])
            for stat in ('mdae','mae','p90'):
                b,f,k=[out[v+'_'+stat] for v in ('B','F','K')]
                out['local_'+stat]=100*(b-f)/b;out['added_'+stat]=100*(f-k)/b
                out['total_'+stat]=100*(b-k)/b;out['relative_F_'+stat]=100*(f-k)/f
                if abs(out['total_'+stat]-out['added_'+stat]-out['local_'+stat])>1.e-10:raise ValueError('partition')
            all_rows.append(out)
    return all_rows
