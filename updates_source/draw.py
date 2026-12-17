"""Regenerate Fig. 8 from two aggregate study outputs; no access to raw observations."""
from fractions import Fraction as F
import csv,sys
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
def read(filename):
    with (HERE/filename).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
pairs=read('pairs.csv')
stops=read('stops.csv')
assert [int(r['rank']) for r in pairs]==list(range(1,79))
y=[float(F(r['mean_shortfall'])) for r in pairs]
assert y==sorted(y) and [int(r['contains_anchor']) for r in pairs]==[1]*12+[0]*66
assert abs(y[7]-1367/30)<.00001 and round(y[11],2)==48.7 and round(y[12],2)==66.8
gains={m:[float(F(r['common15_mean_gain_exact'])) for r in stops if r['model']==m] for m in ('Z','ZK')}
assert gains['Z']==[0]*14 and gains['ZK']==[12997/90]*3+[0]*11
assert [r['last_update'] for r in stops if r['model']=='ZK'][3]=='2002-07-19'
ink='#173142';slate='#526B80';teal='#006E63';rust='#AC4113'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.4,'text.color':ink,
'axes.labelcolor':ink,'axes.linewidth':.56,'axes.edgecolor':'#8296A4','axes.spines.top':False,'axes.spines.right':False,
'xtick.color':slate,'ytick.color':slate,'xtick.labelsize':7.6,'ytick.labelsize':7.6,'axes.titlepad':10,
'axes.titleweight':'bold','axes.titlesize':9.0,'axes.labelpad':5,'pdf.fonttype':42,'svg.fonttype':'none'})
from datetime import date
from matplotlib.lines import Line2D
relative=read('pairs_relative.csv')
rel=[100*float(F(r['mean_shortfall'])) for r in relative]
assert len(rel)==78 and rel==sorted(rel)
assert abs(rel[37]-68.563483)<1e-5
assert [int(r['rank']) for r in relative if int(r['contains_anchor'])]==[1,2,3,8,13,23,31,36,38,41,42,43]
fig=plt.figure(figsize=(176/25.4,139/25.4))
a=fig.add_axes([.102,.544,.368,.322])
b=fig.add_axes([.609,.544,.368,.322])
c=fig.add_axes([.102,.110,.875,.249])
for ax in (a,b,c):
    ax.set_axisbelow(True);ax.grid(axis='y',color='#DEE8EC',lw=.6)
    ax.tick_params(direction='out',length=2.3,pad=3,width=.6)
for ax,source,z,t,title in [(a,pairs,y,8,'(a)   Absolute shortfall'),(b,relative,rel,38,'(b)   Daily fraction missed')]:
    ax.set_title(title,pad=8,loc='left')
    ax.set(xlim=(-1,80),xticks=[1,12,25,40,55,70,78],xlabel='Rank among fixed pairs')
    for flag,marker,col,area in [(0,'^',slate,10),(1,'o',teal,15)]:
        pos=[i for i,r in enumerate(source) if int(r['contains_anchor'])==flag]
        ax.scatter([i+1 for i in pos],[z[i] for i in pos],s=area,marker=marker,color=col,edgecolor='white',lw=.35,zorder=3+flag)
    ax.scatter(t,z[t-1],s=49,marker='o',facecolor='none',edgecolor=ink,lw=.85,zorder=5)
a.set(ylim=(0,260),yticks=[0,50,100,150,200,250],ylabel='Mean shortfall (µS cm⁻¹)')
b.set(ylim=(28,102),yticks=[30,40,50,60,70,80,90,100],ylabel='Mean daily fraction (%)')
a.text(2,215,'With: 30.50–48.70',color=teal,fontsize=7.9)
a.text(2,180,'Without: 66.80–240.07',color=slate,fontsize=7.9)
b.text(2,89,'With: 34.10–68.95%',color=teal,fontsize=7.9)
b.text(2,81,'Without: 44.07–95.99%',color=slate,fontsize=7.9)
for ax,p,tx,txt in [(a,(8,y[7]),(31,23),'Rank 8'),(b,(38,rel[37]),(44,47),'Rank 38')]:
    ax.annotate(txt,xy=p,xytext=tx,ha='left',va='center',fontsize=8.2,arrowprops=dict(arrowstyle='-',lw=.8,shrinkB=4,color=ink))
def key(mark,colour,label,size=4.6,filled=True):
    return Line2D([0],[0],lw=0,marker=mark,markersize=size,markeredgewidth=.9,markerfacecolor=colour if filled else 'none',markeredgecolor=colour,label=label)
fig.legend(handles=[key('o',teal,'With 12.77 m (12 pairs)'),key('^',slate,'Without 12.77 m (66 pairs)'),key('o',ink,'Fixed upper pair',6.5,False)],ncol=3,bbox_to_anchor=(.54,.994),loc='upper center',columnspacing=1.9,frameon=False,handlelength=1.2,handletextpad=.55,fontsize=8.1)
d=[date.fromisoformat(r['last_update']) for r in stops if r['model']=='ZK']
x=[(t-d[0]).days for t in d]
c.set_title('(c)   Gain from continuing to update',loc='left',pad=10)
c.set(xlim=(-.4,16.4),ylim=(-14,174),yticks=[0,50,100,150],xticks=x,xticklabels=[str(t.day) if t.month==7 else '1 Aug' for t in d],xlabel='Last survey date used before holding the selection fixed (July–August 2002)',ylabel='Mean reduction\n(µS cm⁻¹)')
c.scatter(x,gains['ZK'],s=38,marker='s',edgecolor=rust,lw=1.1,facecolor='none',zorder=3)
c.scatter(x,gains['Z'],s=10,marker='o',edgecolor='none',color=teal,zorder=4)
c.text(2.65,143.0,'ZK: 144.41 for 16–18 July',va='center',color=rust,weight='bold',fontsize=8.1,bbox=dict(facecolor='white',edgecolor='none',pad=1.2))
c.annotate('ZK: zero from 19 July',xy=(3,10),xytext=(4.4,68),ha='left',va='center',fontsize=8.2,weight='bold',color=rust,arrowprops=dict(arrowstyle='->',lw=.85,color=rust))
c.text(10,32,'Z: zero at every cutoff',ha='left',color=teal,weight='bold',fontsize=8.2)
c.legend(handles=[key('o',teal,'Z',3.2),key('s',rust,'ZK',5.3,False)],bbox_to_anchor=(1.0,1.255),ncol=2,loc='upper right',columnspacing=1.4,frameon=False,handletextpad=.35,fontsize=8.4)
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('Fig08_updates.pdf')
if out.exists():raise SystemExit('Supply a new PDF filename.')
fig.savefig(out,metadata={'CreationDate':None,'Author':'Hanlin Wu','Title':'Depth choice and the gain from continued updates at Cape Cod'})
plt.close(fig)
print('Created',out,'from 78 pairs and 14 update cutoffs per model.')
