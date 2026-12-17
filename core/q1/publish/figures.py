"""Main article figures: public survey geometry and computed statistics only."""
from art import *
def layouts():
    fig=openfig(180,85)
    gs=fig.add_gridspec(1,3,left=.075,right=.987,bottom=.282,top=.846,wspace=.27)
    ax,bx,cx=[fig.add_subplot(v) for v in gs]
    for a in (ax,bx,cx):
        a.set_aspect('equal');a.grid(lw=.45);a.set_xlabel('Local x (m)',labelpad=2)
        a.tick_params(pad=2)
    ax.set_ylabel('Local y (m)',labelpad=2)
    e=read(OLD/'data/derived/electrodes.csv')
    x,y=pairs(e);center=np.array(json.loads((OLD/'configs/specificity.json').read_text())['center'])[:2]
    for i in range(1,7):
        a,b=pairs(criteria(e,line_id=i));ax.plot(a,b,color=ghost,lw=.72,zorder=1)
    near=np.hypot(x-center[0],y-center[1])<=2
    assert near.sum()==21
    ax.add_patch(Circle(center,2,ec=teal,fc='#E9F5F1',ls='--',lw=1,zorder=2))
    ax.scatter(x[~near],y[~near],c=ink,s=7,ec='white',lw=.35,zorder=4)
    ax.scatter(x[near],y[near],c=teal,s=8,ec='white',lw=.35,zorder=4)
    ax.scatter(*center,c=orange,marker='*',s=88,lw=.55,ec='white',zorder=6)
    ax.set(xlim=(-1,16),ylim=(-1,16),xticks=[0,5,10,15],yticks=[0,5,10,15])
    head(ax,'a','Maryland')
    legend(ax,[symbol('Surface electrode',ink,'o',2.5),symbol('Within 2 m',teal,'o',2.8),symbol('Injection well',orange,'*',6.)],x=-.04,y=-.303,handlelength=1.1,fontsize=7.05,labelspacing=.26)
    holes=read('external_na/derived/electrodes.csv')[::24];xx,yy=pairs(holes)
    bx.axvline(7,color=teal,ls=(0,(3,2)),lw=.9,zorder=2)
    bx.plot([2,12],[5,5],lw=.7,c=ghost,zorder=2)
    bx.scatter(xx[2:],yy[2:],s=36,marker='s',c=teal,ec='white',lw=.6,zorder=5)
    bx.scatter(xx[:2],yy[:2],s=33,marker='s',c='white',ec=ink,lw=1.15,zorder=5)
    for j,(u,v) in enumerate(zip(xx,yy)):
        bx.annotate('H'+str(j+1),(u,v),xytext=((0,-12) if j<2 else (5,-2.5)),textcoords='offset points',
             ha='center' if j<2 else 'left',fontsize=7.3,color=ink,weight='bold')
    for u,v,label,c,m in [(2,5,'I',orange,'*'),(7,5,'MLS',purple,'D'),(12,5,'P',blue,'v')]:
        bx.scatter(u,v,s=78 if m=='*' else 31,marker=m,c=c,ec='white',lw=.6,zorder=5)
        bx.annotate(label,(u,v),xytext=(0,6),textcoords='offset points',ha='center',color=c,fontsize=7.4,weight='bold')
    bx.set(xlim=(-1.5,15.5),ylim=(-3.5,13.5),xticks=[0,5,10,15],yticks=[0,5,10])
    head(bx,'b','Cape Cod')
    legend(bx,[symbol('Training boreholes',teal,'s',4),symbol('Test boreholes',ink,'s',4,face='white'),
            Key([],[],ls='--',color=teal,lw=.9,label='Reflection plane')],x=-.045,y=-.303,handlelength=1.35,fontsize=7.05,labelspacing=.26)
    orig=read('external_eu/farum/electrodes.csv')[::32];src=read('external_eu/farum/sources.csv')
    for ev,c,m in [('F1',orange,'^'),('F2',blue,'o')]:
        r=criteria(src,event=ev);cx.scatter(*pairs(r),marker=m,s=29 if ev=='F1' else 18,
                    fc=c if ev=='F1' else 'white',ec=c,lw=.9,zorder=4)
    offsets=[(3,-7),(3,-7),(3,-7),(3,-7),(4,-9),(-13,-10),(-11,-10),(-8,-11),(6,1)]
    for j,r in enumerate(orig):
        x,y=[float(r[k]) for k in ['x_m','y_m']];used=r['hole'] in {'E2','E5','E6','E7','E8','E9'}
        cx.scatter(x,y,ec=ink if used else slate,fc=ink if used else 'white',lw=.8,marker='s',s=21,zorder=5)
        cx.annotate(r['hole'],(x,y),xytext=offsets[j],textcoords='offset points',fontsize=6.8,color=ink if used else slate)
    cx.set(xlim=(-4.35,7.25),ylim=(-7.35,4.25),xticks=[-4,-2,0,2,4,6],yticks=[-6,-4,-2,0,2,4])
    head(cx,'c','Farum')
    legend(cx,[symbol('Borehole in analysis',ink,'s',4),symbol('First injection layout',orange,'^',4.3),
               symbol('Second layout',blue,'o',4.1,face='white')],x=-.06,y=-.303,handlelength=1.1,fontsize=7.05,labelspacing=.26)
    save(fig,'Fig01_arrays')
def gains():
    data=results();table('field_comparison.csv',data)
    fig=openfig(180,124)
    spec=fig.add_gridspec(2,2,left=.087,right=.918,bottom=.156,top=.84,width_ratios=[1.07,1.0],height_ratios=[1.65,1],wspace=.42,hspace=.63)
    ax=fig.add_subplot(spec[:,0]);bx=fig.add_subplot(spec[0,1]);cx=fig.add_subplot(spec[1,1])
    for axis,site,letter,labels,xlim,tick in [
        (ax,'Maryland','a',['t03','t04','t05','t09','t10','t11','t12'],(-15,60),15),
        (bx,'Cape Cod','b',['Pre-salt','Days 0–2','Days 3–5','Day ≥6'],(-15,16),5),
        (cx,'Farum','c',['First','Second'],(-1.1,.10),.25)]:
        subset=criteria(data,site=site);n=len(subset)
        head(axis,letter,site,1.07 if letter=='a' else (1.125 if letter=='b' else 1.155))
        axis.set_xlim(xlim);axis.set_ylim(n-.46,-.55);axis.xaxis.set_major_locator(MultipleLocator(tick))
        axis.set_yticks(np.arange(n),labels);axis.tick_params(axis='y',length=0,pad=5)
        axis.spines.left.set_visible(False)
        aformat(axis,'x')
        for i,r in enumerate(subset):
            start=r['local_mdae'];end=r['total_mdae'];added=r['added_mdae']
            if i>0:axis.axhline(i-.5,c=grid,lw=.5,zorder=-2)
            axis.plot([start,end],[i,i],c=ink,lw=1.4,zorder=3)
            axis.plot(start,i,'o',mfc='white',mec=teal,mew=1.32,ms=5,zorder=4)
            axis.plot(end,i,'D',mfc=orange,mec='white',mew=.5,ms=5,zorder=5)
            axis.text(1.045,i,pp(added,2),va='center',ha='left',fontsize=7.45,color=ink,
                      transform=axis.get_yaxis_transform(),fontvariant='normal')
        axis.text(1.04,1.07 if letter=='a' else (1.125 if letter=='b' else 1.155),'Added',fontsize=7.45,weight='bold',va='bottom',transform=axis.transAxes)
        if axis==cx:axis.xaxis.set_major_formatter(FuncFormatter(lambda x,p:('0' if abs(x)<1e-5 else f'{x:.2f}').replace('-','−')))
    ax.axhline(2.5,c=slate,lw=.8)
    for a in (ax,cx):a.set_xlabel('Reduction in error relative to B (%)')
    fig.legend(handles=[symbol('F: location chosen in training',teal,'o',5,face='white'),
        symbol('K: recorded location',orange,'D',4.4),Key([],[],ls='-',color=ink,lw=1.4,label='Difference in percentage points')],
        ncols=3,loc='upper center',bbox_to_anchor=(.506,.996),fontsize=7.45,columnspacing=1.6,handlelength=1.4)
    save(fig,'Fig02_value')
def far():
    raw=read('coverage/results/risks.csv');loc=read('coverage/location/results/contrasts.csv')
    fig=openfig(180,89)
    gs=fig.add_gridspec(1,2,left=.16,right=.97,top=.827,bottom=.23,wspace=.38,width_ratios=[1.05,1])
    ax,bx=fig.add_subplot(gs[0]),fig.add_subplot(gs[1])
    names=['full','uniform','stratified','electrode','near']
    labels=['Full training','Random rows','Stratified rows','Whole electrodes','Remove near']
    head(ax,'a','Same 591 test configurations',1.1,x=-.36,size=8.25)
    head(bx,'b','Change in the two contributions',1.1,x=-.11,size=8.25)
    aformat(ax,'x');ax.spines.left.set_visible(False);ax.tick_params(axis='y',length=0)
    ax.set_yticks(np.arange(5),labels,fontsize=7.05);ax.set_ylim(4.5,-.5);ax.set_xlim(-.012,.357)
    ax.set_xlabel('B minus K error (scaled log units)',fontsize=7.45)
    ax.xaxis.set_major_locator(MultipleLocator(.1))
    for i,label in enumerate(names):
        for k,(c,ep,m) in enumerate([(teal,'t03','o'),(blue,'t04','s')]):
            v=one(raw,population='common',epoch=ep,metric='mdae',policy='scaled',method=label)
            y=i+(k-.5)*.30
            ax.plot([float(v['G_q025']),float(v['G_q975'])],[y,y],lw=1.1,c=c)
            ax.plot(float(v['G']),y,marker=m,ms=4.5,mec='white',mew=.4,mfc=c,ls='none')
    legend(ax,[symbol('t03',teal,'o',3.7),symbol('t04',blue,'s',3.7)],x=.1,y=-.245,n=2,handlelength=1.2)
    aformat(bx);bx.set_xlim(-.55,3.55)
    labs=['t03','t04','t03','t04'];eps=['t03','t04']*2
    for j,ep in enumerate(eps):
        pol='fixed' if j<2 else 'scaled'
        r=one(loc,population='common',epoch=ep,metric='mdae',policy=pol)
        u,v=float(r['delta_local']),float(r['delta_premium'])
        bx.bar([j-.17,j+.17],[u,v],width=.305,color=[teal,orange],ec='white',lw=.45,zorder=3)
    bx.axvline(1.5,ls='--',lw=.75,color=ghost)
    bx.set_ylim(-.065,.255);bx.set_yticks([-.05,0,.05,.1,.15,.2,.25]);bx.set_ylabel('Advantage lost after removal',fontsize=7.45)
    bx.set_xticks(range(4),labs)
    for p,l in zip((.257,.745),('Fixed penalty','Scaled penalty')):
        bx.text(p,-.172,l,ha='center',transform=bx.transAxes,fontsize=7.1)
    legend(bx,[Patch(color=teal,label='Local response'),Patch(color=orange,label='Location')],x=-.09,y=-.245,n=2,handlelength=1.1,fontsize=7.15)
    save(fig,'Fig03_coverage')
if __name__=='__main__':
    layouts();gains();far()
