"""Reproduce the two-panel location map offline from clipped Natural Earth geometry."""
from pathlib import Path
import os
os.environ['SOURCE_DATE_EPOCH']='1797465600'
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, patheffects as pe
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch
from matplotlib.lines import Line2D
import numpy as np
import gzip,json,math
D=Path(__file__).resolve().parent
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.2,'pdf.fonttype':42,'svg.fonttype':'none',
    'axes.linewidth':.6,'axes.edgecolor':'#4d6168','xtick.color':'#273f49','ytick.color':'#273f49',
    'xtick.major.size':2.6,'ytick.major.size':2.6,'axes.unicode_minus':True,'text.color':'#162f39'})
data=json.loads(gzip.decompress((D/'coasts.json.gz').read_bytes()))
ink='#162f39'
sea='#dceef3'
shore='#567f90'
land='#f7f4e9'
water='#245c73'
marker='#983d16'
dw,dh=166,110
fig=plt.figure(figsize=(dw/25.4,dh/25.4),facecolor='white')
def txt(x,y,s,b=False,size=8.2,c=ink,align='left'):
    return fig.text(x/dw,y/dh,s,fontsize=size,weight='bold' if b else 'normal',color=c,ha=align,va='center')
def line(xa,ya,xb,yb,clr=ink,lw=.65,ls='-'):
    fig.add_artist(Line2D([xa/dw,xb/dw],[ya/dh,yb/dh],color=clr,lw=lw,ls=ls,transform=fig.transFigure))
def trace(ax,rows,fill,color,linewidth,z):
    for row in rows:
        coordinates=row['coordinates']
        if row['type']=='Polygon':
            path=MPath.make_compound_path(*[MPath(ring,closed=True) for ring in coordinates])
            ax.add_patch(PathPatch(path,fc=fill,ec=color,lw=linewidth,zorder=z,joinstyle='round'))
        if row['type']=='LineString':
            x,y=zip(*coordinates)
            ax.plot(x,y,c=color,lw=linewidth,zorder=z,ls=(0,(4,2)) if z==5 else '-',solid_capstyle='round')
def label(ax,x,y,s,c=ink,b=False,fs=8.2,ang=0,bg=land):
    t=ax.text(x,y,s,fontsize=fs,fontstyle='italic' if c==water else 'normal',color=c,weight='bold' if b else 'normal',ha='center',va='center',rotation=ang,zorder=9,linespacing=1.14)
    t.set_path_effects([pe.Stroke(linewidth=1.8,foreground=bg)])
    ax.text(x,y,s,fontsize=fs,fontstyle='italic' if c==water else 'normal',color=c,weight='bold' if b else 'normal',ha='center',va='center',rotation=ang,zorder=9,linespacing=1.14)
    return t
def locate(ax,x,y,s,tx,ty):
    ax.plot([x,tx],[y,ty],lw=.85,color=marker,zorder=10)
    ax.plot(x,y,marker='o',ms=7,markeredgewidth=1.2,mec='white',mfc=marker,zorder=11)
    ax.text(tx,ty,s,ha='center',va='center',linespacing=1.15,fontsize=8.5,weight='bold',color=marker,zorder=12,bbox={'facecolor':'white','edgecolor':'none','boxstyle':'square,pad=.2'})
def draw(panel,k,boxx,y0,width,xt,yt,heading):
    dat=data[k]
    x1,y1,x2,y2=dat['bounds']
    latitude=(y1+y2)/2
    xr,yr=x2-x1,y2-y1
    height=width*yr/(xr*math.cos(math.radians(latitude)))
    ax=fig.add_axes([boxx/dw,y0/dh,width/dw,height/dh],facecolor=sea,ylim=[y1,y2],xlim=[x1,x2])
    ax.set_xticks(xt,[f'{abs(v)}°'+('W' if v<0 else 'E') for v in xt])
    ax.set_yticks(yt,[f'{v}°N' for v in yt])
    ax.tick_params(axis='both',pad=1.6,labelsize=8)
    for edge in ax.spines.values():edge.set_zorder(15)
    trace(ax,dat['land'],land,shore,.36,1)
    trace(ax,dat['river'],'none','#72a1b2',.46,2)
    trace(ax,dat['lakes'],sea,shore,.4,3)
    trace(ax,dat['border'],'none',ink,.9,5)
    for x in xt:ax.axvline(x,color='#84969b',lw=.32,ls=(0,(1.8,3.1)),zorder=4,alpha=.65)
    for y in yt:ax.axhline(y,color='#84969b',lw=.32,ls=(0,(1.8,3.1)),zorder=4,alpha=.65)
    txt(boxx,106,panel,True,10.7)
    txt(boxx+5.2,106,heading,True,9.1)
    return ax
a=draw('a','US',11.2,36.7,70,[-80,-75,-70],[38,41,44],'Northeastern USA')
b=draw('b','DK',94.3,36.7,70,[7,10,13],[54,55,56,57],'Denmark and adjacent coasts')
label(a,-77.75,45.68,'Canada',b=True,fs=9)
label(a,-78.85,40.72,'USA',b=True,fs=9)
label(a,-70.52,37.7,'North Atlantic\nOcean',water,fs=8.7,bg=sea)
label(a,-77.84,43.72,'Lake Ontario',water,fs=8,bg=sea)
locate(a,-70.5,41.7,'Cape Cod',-69.02,40.2)
locate(a,-75.7,38.2,'Princess Anne',-77.73,37.25)
label(b,9.63,56.34,'Denmark',b=True,fs=8.9)
label(b,9.12,54.27,'Germany',b=True,fs=8.9)
label(b,13.16,57.12,'Sweden',b=True,fs=8.9)
label(b,7.18,56.74,'North\nSea',water,bg=sea)
label(b,11.40,57.24,'Kattegat',water,bg=sea)
label(b,12.79,54.78,'Baltic Sea',water,bg=sea)
locate(b,12.4,55.8,'Farum',13.13,55.37)
txt(1,26.2,'Legend',True)
fig.add_artist(Line2D([20/dw],[26.2/dh],marker='o',ms=6,mfc=marker,mec='white',transform=fig.transFigure))
txt(23,26.2,'Study area')
line(48,26.2,57,26.2,ink,.95,(0,(4,2)))
txt(59,26.2,'International land boundary')
line(109,26.2,117,26.2,shore,.8)
txt(119,26.2,'River or shoreline')
line(1,22.4,165,22.4,'#849ba0',.6)
for x,place,first,second in [(1,'Cape Cod, Massachusetts','Glacial outwash of stratified','sand and gravel'),(58,'Princess Anne, Maryland','Fine sand with a thin','coarse gravel layer'),(114,'Farum, Denmark','Sandy till overlying','meltwater sand')]:
    txt(x,17.7,place,True,8.6,marker)
    txt(x,11.9,first)
    txt(x,7.1,second)
fig.savefig(D/'Location.pdf',metadata={'Title':'Regional hydrogeological settings of the three field experiments','Creator':'Matplotlib, Natural Earth base layers','Author':''})
fig.savefig(D/'Location.png',dpi=600,facecolor='white')
plt.close(fig)
