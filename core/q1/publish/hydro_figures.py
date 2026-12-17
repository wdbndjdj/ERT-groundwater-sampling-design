"""Hydrologic context, sampling geometry and consequences. All points from this analysis."""
from art import *
from scipy.spatial import ConvexHull
from itertools import combinations
FOLDER=Path('sampling/water_score')
def context():
    fig=openfig(180,152)
    gs=fig.add_gridspec(3,1,left=.133,right=.966,top=.906,bottom=.091,hspace=.625,height_ratios=[1.14,1.,.87])
    a,b,c=[fig.add_subplot(g) for g in gs]
    raw=read('external_na/water_analysis/daily.csv')
    survey=read(CA/'dates.csv')
    mirror=criteria(read(CA/'mirror.csv'),predictor='primary',flag=0)
    start=dt.date(2002,7,16)
    for ax in (a,b,c):
        ax.set(xlim=(-2.72,18.55))
        ax.set_xticks([-2,*range(0,19,2)],['Pre',*map(str,range(0,19,2))])
        ax.axvline(-1,c=slate,ls=':',lw=.8,zorder=0)
        ax.tick_params('x',labelbottom=ax is c,length=2.6)
        ax.axvspan(2.5,5.5,fc=light,ec='none',zorder=-3)
        for x in [2.5,5.5]:ax.axvline(x,c=ghost,ls=(0,(3,2)),lw=.75,zorder=-1)
        aformat(ax)
    for t,label in [(1,'Days 0–2'),(4,'Days 3–5'),(12,'Days 6–18')]:
        a.text(t,1.045,label,transform=a.get_xaxis_transform(),ha='center',va='bottom',color=slate,fontsize=7.4)
    water={}
    head(a,'a','Water at the central sampler and the outlet',1.24,x=-.125)
    for name,colr,m,desc in [('mls_O',teal,'o','16.43 m'),('mean15',purple,'s','15-depth mean'),('OUTLET',blue,'^','Outlet')]:
        values=criteria(raw,channel=name,phase='post')
        t=np.array([(months(x['date'])-start).days for x in values]);y=col(values,'mean_change_vs_last')
        for d,e in zip(t,y):
            if d<=18:water.setdefault(d,{})[name]=e
        a.plot(t[t<=18],y[t<=18],color=colr,marker=m,ms=4.,mew=.45,mec='white',lw=1.,label=desc,zorder=4)
    a.set_ylabel('Conductance change\n(µS cm$^{-1}$)');a.set(ylim=(-96,388),yticks=[-50,0,100,200,300])
    a.legend(ncols=1,loc='upper right',bbox_to_anchor=(.99,.98),handlelength=2)
    head(b,'b','Electrical prediction across six borehole pairs',1.13,x=-.125)
    days=sorted({int(t['day']) for t in survey if t['series']=='main' and int(t['day'])>=0})
    assert days==list(range(11))+[12,14,16,18]
    days=[-1]+days;coords=np.array([-2,*days[1:]])
    M={};summary=[]
    for m,clr,marker,label,j in [('F',teal,'o','Search',-.16),('K',orange,'D','Injection',0),('pump',blue,'v','Pumping',.16)]:
        y=[float(one(survey,series='main',model=m,day=i)['gain_B_pct']) for i in days];M[m]=y
        b.scatter(coords+j,y,marker=marker,c=clr,s=17,edgecolors='white',linewidths=.42,label=label,zorder=5)
        b.vlines(coords+j,np.minimum(0,y),np.maximum(0,y),colors=clr,alpha=.45,lw=.68,zorder=3)
    b.set_ylabel('Error reduction\nrelative to B (%)')
    b.legend(ncols=3,loc='lower right',bbox_to_anchor=(1.,1.08),handlelength=.8)
    lo,hi=np.min(list(M.values())),np.max(list(M.values()))
    b.set_ylim(min(-17,lo-2),max(17,hi+2))
    head(c,'c','Preference on the reflected pair',1.13,x=-.125)
    for i,d in enumerate(days):
        s=criteria(mirror,day=d);pos=coords[i]
        D=col(s,'D').mean();I=col(s,'MAE_I').mean();P=col(s,'MAE_P').mean()
        E=(I+P)/2-D;C=(P-I)/(2*D)
        assert E>=0 and abs(C)<=1+1e-8
        c.vlines(pos,0,C,color=orange if C>0 else blue,lw=1.3)
        c.plot(pos,C,marker='D' if C>0 else 'v',ms=4.6,mec='white',mew=.45,c=orange if C>0 else blue,ls='none')
        summary.append(dict(day=d,n_surveys=len(s),gain_F=M['F'][i],gain_K=M['K'][i],gain_P=M['pump'][i],D=D,E=E,C=C))
    table('cape_calendar.csv',summary)
    c.set(ylabel='Signed preference, C',xlabel='Calendar days since 16 July 2002',ylim=(-1.06,1.06),yticks=[-1,-.5,0,.5,1])
    legend(c,[symbol('Injection favoured',orange,'D',3.5),symbol('Pumping favoured',blue,'v',4)],
           x=.46,y=1.244,n=2,handlelength=.8)
    save(fig,'Fig04_calendar')
def hull():
    fig=openfig(180,109)
    gs=fig.add_gridspec(1,2,left=.095,right=.965,bottom=.215,top=.815,wspace=.36,width_ratios=[.9,1])
    a,b=[fig.add_subplot(g) for g in gs]
    geo=read('sampling/depth/features.csv')
    z=col(geo,'depth_m')
    feat=np.round(np.array([[float(r[w]) for w in ('z1','z2')] for r in geo]),8)
    depths=np.arange(6,31,4)
    first=[next(i for i,r in enumerate(geo) if int(r['layer'])==j) for j in range(6)]
    keys=feat[first]
    head(a,'a','Delivery interval and sampling ports',1.15,x=-.195,size=8.3)
    a.set(ylabel='Depth below ground (m)',xlabel='Block-averaged weight',ylim=(30.5,5.5),xlim=(-.195,1.09),xticks=[0,.25,.5,.75,1],yticks=depths)
    a.grid(axis='y')
    for v,c,ls,lab in [(keys.sum(1),ink,'-','Full'),(keys[:,0],teal,'--','Upper'),(keys[:,1],orange,'-.','Lower')]:
        a.stairs(v,depths,baseline=None,orientation='horizontal',color=c,ls=ls,lw=1.5,label=lab,zorder=3)
    a.axvline(-.102,color=ghost,lw=1.2,zorder=2)
    a.scatter(np.full(len(z),-.102),z,s=14,c=ink,edgecolors='white',lw=.5,zorder=4)
    a.axhline(14.6,color=slate,lw=.7,ls=':')
    a.text(.43,15.05,'14.6 m',ha='center',va='top',fontsize=7.1,color=dark)
    a.text(.48,24.4,'22.2 m',ha='center',va='center',fontsize=7.1,color=dark)
    a.annotate('',xy=(.99,22.2),xytext=(.63,24.05),arrowprops=dict(arrowstyle='-',lw=.75,color=slate))
    a.legend(loc='upper center',bbox_to_anchor=(.5,1.108),ncol=3,columnspacing=.95,handlelength=1.65,fontsize=7.2)
    head(b,'b','Which pairs maximize the electrical score?',1.15,x=-.15,size=8.3)
    pairs_={t:np.round(feat[list(t)].mean(axis=0),10) for t in combinations(range(13),2)}
    x,counts=np.unique(np.stack(list(pairs_.values())),axis=0,return_counts=True)
    convex=ConvexHull(x);poly=x[convex.vertices]
    assert len(poly)==5 and len(x)==21 and counts.sum()==78
    b.set_aspect('equal',adjustable='box')
    b.set(xlim=(-.092,1.08),ylim=(-.085,1.09),xticks=[0,.25,.5,.75,1],yticks=[0,.25,.5,.75,1],xlabel='Mean upper weight',ylabel='Mean lower weight')
    b.grid();b.fill(*poly.T,fc='#F2F6F7',ec=ink,lw=1.,zorder=2)
    b.scatter(*x.T,s=19,c=slate,ec='white',lw=.6,zorder=3)
    top=np.abs(x.sum(axis=1)-1)<1e-10
    assert top.sum()==3 and counts[top].sum()==6
    b.plot(*x[top].T,c=orange,lw=2.7,zorder=4)
    b.scatter(*x[top].T,s=23,c=orange,marker='D',ec='white',lw=.6,zorder=5)
    point=pairs_[(2,3)];b.scatter(*point,s=64,marker='o',fc='white',ec=teal,lw=1.3,zorder=6)
    b.scatter(*point,s=18,c=teal,marker='o',ec='white',lw=.3,zorder=7)
    b.annotate('Six ties (1 + 4 + 1)',xy=x[top][1],xytext=(.714,.88),arrowprops=dict(arrowstyle='-',color=orange,lw=.9),
               ha='center',va='bottom',fontsize=7.6,color=orange,weight='bold')
    b.annotate('10.85 and 12.77 m',xy=point,xytext=(.431,.182),ha='center',va='bottom',fontsize=7.2,
               color=teal,weight='bold',arrowprops=dict(arrowstyle='-',color=teal,lw=.85,connectionstyle='arc3,rad=0.15'))
    b.text(.96,.978,'78 pairs  /  21 distinct points',ha='right',va='top',fontsize=7.15,transform=b.transAxes)
    fig.text(.539,.027,'',ha='center')
    save(fig,'Fig05_choices')
def outcomes():
    data=criteria(read(FOLDER/'frontier_daily.csv'),variant='primary')
    agg=criteria(read(FOLDER/'frontier_summary.csv'),variant='primary')
    summ=criteria(read(FOLDER/'summary.csv'),variant='primary')
    fig=openfig(180,147)
    gs=fig.add_gridspec(2,1,left=.177,right=.962,top=.874,bottom=.082,hspace=.6,height_ratios=[1.06,1.22])
    a,b=[fig.add_subplot(g) for g in gs]
    head(a,'a','Next-date increase above baseline',1.24,x=-.198)
    dd=criteria(data,model='K');date=[months(r['target']) for r in dd]
    labels=[str(v.day) if v.month==7 else 'Aug '+str(v.day) for v in date]
    xx=np.arange(len(dd));best=col(dd,'oracle')
    aformat(a,zero=False);a.bar(xx,best,width=.76,ec=ghost,lw=.4,fc='#DCE5E8',zorder=1)
    for m,c,v,delta in [('K',orange,'D',-.105),('Z',teal,'o',.105)]:
        y=col(criteria(data,model=m),'utility');a.scatter(xx+delta,y,s=20,marker=v,c=c,edgecolors='white',lw=.58,zorder=4)
    a.set_xticks(xx,labels,rotation=0,ha='center',fontsize=7.15)
    a.set(xlim=(-.6,14.65),ylim=(-53,1090),yticks=[0,250,500,750,1000],ylabel='Increase (µS cm$^{-1}$)')
    a.text(.5,-.232,'Target date in July or August 2002',ha='center',va='top',transform=a.transAxes)
    legend(a,[Patch(fc='#DCE5E8',ec=ghost,label='Best of 13 ports'),symbol('K: fixed location',orange,'D',4.3),symbol('Z: split interval',teal,'o',4.8)],x=-.012,y=1.165,n=3,handlelength=1.4,columnspacing=2.)
    head(b,'b','Average shortfall from the best available port',1.145,x=-.198)
    order=['K','Z','ZK','upper','persistence','centre','background','uniform']
    labels=['Fixed location, K','Split interval, Z','Split + well, ZK','Upper only','Full profile','Near 14.6 m','Distributed','Uniform']
    b.set(xlim=(0,172),ylim=(7.55,-.55),yticks=np.arange(len(order)),yticklabels=labels)
    b.set_xlabel('Mean shortfall (µS cm$^{-1}$)')
    b.set_xticks(np.arange(0,151,25));b.tick_params('y',pad=6,length=0)
    b.grid(axis='x');b.axhline(2.5,color=ghost,lw=.68,zorder=2)
    for i,m in enumerate(order):
        if i<=2:
            v=one(agg,model=m);lo=float(v['floor']);extra=float(v['selection']);val=float(v['regret'])
            b.barh(i,lo,color=teal,height=.59,zorder=3);b.barh(i,extra,left=lo,color='#E7AC70',height=.59,zorder=3)
        else:
            if m=='upper':
                rule=one(read('sampling/resolution/scores.csv'),width=4,readout='block',model=m,k=2,precision=8)
            else:
                rule=one(summ,model=m)
            val=float(rule['regret']);b.barh(i,val,height=.59,color='#97ADB9',zorder=3)
        b.text(val+2.,i,fmt(val,2),ha='left',va='center',fontsize=7.35)
    legend(b,[Patch(fc=teal,label='Daily hindsight minimum'),Patch(fc='#E7AC70',label='Above minimum'),Patch(fc='#97ADB9',label='Other comparisons')],x=0,y=1.094,n=3,handlelength=1.25,columnspacing=1.25,fontsize=7.1)
    save(fig,'Fig06_sampling')
if __name__=='__main__':context();hull();outcomes()
