"""Value of changing sampling depths. Data-driven vector graphics only."""
from fractions import Fraction as F
from art import *
T=ROOT/'thresholds'
sys.path.insert(0,str(T))
from cape import panels
from envelope import tables,integral
def make():
    c=read(T/'reproduced/cape_4_block.csv')
    s,cap,ad,pairs,sites,com,alt=tables(panels()['cape_4_block'])
    n=15
    assert len(s)==len(c)==49
    for k,x in dict(threshold=s,maximum=cap,**ad).items():assert x==[F(t[k]) for t in c]
    fr=np.array(list(map(float,s)))
    out=[z-k for k,z in zip(ad['K'],ad['Z'],strict=True)]
    g=np.array([float(n*x) for x in out])
    cut=s[next(i for i,v in enumerate(out) if v>0)]
    assert cut==F(183,2) and all((x<0 if t<cut else x>0) for t,x in zip(s[:-1],out[:-1],strict=True))
    assert integral(out,s)==F(277,9)
    # A two-threshold maximizer, possibly not unique, checked without using the LP basis.
    def xy(h):return tuple(n*h[s.index(t)] for t in (F(13,2),F(16)))
    pairs2=collections.Counter(xy(h) for h in com[0])
    assert len(pairs)==sum(pairs2.values())==78 and all(x.denominator==1 and y.denominator==1 for x,y in pairs2)
    p=xy(ad['persistence'])
    assert p==(14,9) and max(a+b for a,b in pairs2)==18
    assert F(sum(p)-18,30)==F(one(read(T/'reproduced/summary.csv'),panel='cape_4_block',policy='persistence')['exact_D'])
    num=np.array([float(n*v) for v in ad['persistence']])
    base=np.array([float(n*F(t['best_common'])) for t in c])
    assert np.isclose(max(num-base),2)
    fig=openfig(180,137)
    a=fig.add_axes([.099,.631,.871,.274])
    head(a,'a','Which model more often captures an increase above the threshold?',y=1.115)
    a.grid(axis='y')
    a.axhline(0,color=slate,lw=.77)
    a.set_ylabel('Extra dates for Z vs K')
    a.set_xlabel('Threshold for the rise in specific conductance (µS cm⁻¹)')
    a.set_xlim(-3,1001);a.set_ylim(-1.69,2.22)
    a.set_xticks([0,200,400,600,800,1000]);a.set_yticks([-1.5,-1,-.5,0,.5,1,1.5,2])
    i=s.index(cut)
    a.fill_between(fr[i:],g[i:],0,step='post',color=teal,alpha=.20)
    a.step(fr[:i+1],g[:i+1],where='post',color=orange,lw=1.36)
    a.fill_between(fr[:i+1],g[:i+1],0,step='post',color=orange,alpha=.23)
    a.step(fr[i:],g[i:],where='post',color=teal,lw=1.42)
    a.axvline(float(cut),ls=':',color=ink,lw=.78)
    a.text(109,1.69,'91.5 µS cm⁻¹',fontsize=7.7,color=dark,ha='left',va='center')
    a.text(190,-.99,'K exceeds lower thresholds more often',color=orange,va='center',fontsize=7.6)
    a.annotate('',xy=(47,-.44),xytext=(184,-.98),arrowprops=dict(arrowstyle='->',lw=.78,color=orange))
    a.text(777,1.64,'Z exceeds higher thresholds more often',va='center',ha='center',color=teal,fontsize=7.6)
    b=fig.add_axes([.099,.116,.38,.315])
    d=fig.add_axes([.597,.116,.373,.315])
    head(b,'b','One threshold at a time',y=1.15)
    head(d,'c','One pair for both thresholds',y=1.15)
    b.set_xlim(0,24);b.set_ylim(4.45,15.75);b.set_ylabel('Dates exceeding threshold')
    b.set_xticks(range(0,25,4));b.set_yticks([5,7,9,11,13,15]);b.grid(axis='y')
    b.set_xlabel('Threshold (µS cm⁻¹)')
    b.step(fr,base,where='post',lw=1.45,color=dark,zorder=2,ls='--')
    b.step(fr,num,where='post',lw=1.46,color=blue,zorder=3)
    for x,y in zip((6.5,16),p,strict=True):
        b.vlines(x,5.64,float(y),color=purple,ls=':',lw=.8)
        b.plot(x,float(y),'o',mfc='white',mec=purple,ms=4.8,mew=1.25,zorder=5)
    b.text(6.5,5.10,'6.5',ha='center',va='bottom',bbox=dict(fc='white',ec='none',pad=.65),color=purple,fontsize=7.2)
    b.text(16,5.10,'16',ha='center',va='bottom',bbox=dict(fc='white',ec='none',pad=.65),color=purple,fontsize=7.2)
    legend(b,[Key([],[],color=blue,label='Persistence'),Key([],[],color=dark,ls='--',label='Best fixed at each cutoff')],x=-.05,y=1.104,n=2,fontsize=6.9,handlelength=1.55,columnspacing=.95)
    d.set_xlim(-.6,15.72);d.set_ylim(-.53,10.54);d.set_xticks([0,3,6,9,12,15]);d.set_yticks(range(0,11,2))
    d.grid(axis='both')
    d.set_xlabel('Dates above 6.5 µS cm⁻¹')
    d.set_ylabel('Dates above 16 µS cm⁻¹')
    x,y=zip(*pairs2)
    d.plot([7.5,15.6],[10.5,2.4],lw=1,ls='--',color=dark,zorder=2)
    d.scatter(list(map(float,x)),list(map(float,y)),s=17,color=slate,edgecolors='white',linewidth=.46,zorder=3)
    d.plot([14],[9],marker='D',ms=5.9,color=blue,mec='white',mew=.6,zorder=4)
    d.text(.15,9.45,'Persistence: 14 + 9',ha='left',va='center',color=blue,fontsize=7.3)
    d.text(9.1,.95,'Best sum: 18',ha='left',va='center',fontsize=7.2)
    d.annotate('',xy=(14.6,3.4),xytext=(14.05,1.41),arrowprops=dict(arrowstyle='->',lw=.75,color=ink))
    legend(d,[symbol('Fixed pairs',slate,'o',3.5),symbol('Persistence',blue,'D',4)],x=0,y=1.104,n=2,fontsize=7,handlelength=1.2)
    save(fig,'Fig07_thresholds')
if __name__=='__main__':make()
