"""Two 160 mm vector figures. Inputs are aggregate CSVs only, never raw field arrays."""
import argparse
import os
import sys
from plot_data import (HERE, DESIGNS, PHASES, BUDGETS, BODY_X, check, one, field,
                       nonlinear, write, manifest, digest, json)

os.environ['SOURCE_DATE_EPOCH'] = '1797379200'
os.environ['MPLCONFIGDIR'] = str(HERE / '.plot_cache')
for env in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[env] = '1'
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter
import numpy as np

# Palette and typography follow publish/art.py. Do not import that module:
# its initialisation creates paths in the main manuscript tree.
ink = '#172E3B'
dark = '#3C5362'
slate = '#687B88'
ghost = '#ACBAC1'
grid = '#DCE4E7'
blue = '#28649C'
teal = '#007967'
orange = '#BF521E'
purple = '#6E4884'
light = '#EFF5F7'

plt.rcParams.update({
    'pdf.fonttype':42, 'ps.fonttype':42, 'font.family':'DejaVu Sans',
    'font.size':8.1, 'axes.labelsize':8.0, 'legend.fontsize':7.4,
    'xtick.labelsize':7.2, 'ytick.labelsize':7.2, 'text.color':ink,
    'axes.labelcolor':ink, 'axes.edgecolor':slate, 'ytick.color':dark, 'xtick.color':dark,
    'axes.spines.top':False, 'axes.spines.right':False, 'axes.linewidth':.65,
    'lines.linewidth':1.25, 'axes.axisbelow':True, 'legend.frameon':False,
    'mathtext.fontset':'dejavusans', 'savefig.pad_inches':0,
    'ytick.major.width':.55, 'xtick.major.width':.55, 'ytick.major.size':2.5,
    'xtick.major.size':2.5, 'grid.color':grid, 'grid.linewidth':.5, 'grid.linestyle':'-',
    'legend.borderpad':.1, 'legend.handletextpad':.5, 'legend.columnspacing':1.25,
    'legend.labelspacing':.44, 'axes.labelpad':4, 'pdf.compression':6,
    'path.simplify':False, 'figure.dpi':130,
})


def fmt(x, digits=3):
    return f'{x:.{digits}f}'.replace('-', '−')


def head(ax, tag, label, y=1.08):
    ax.text(0, y, '(' + tag + ')  ' + label, weight='bold', fontsize=8.5,
            ha='left', va='bottom', transform=ax.transAxes)


def marker(c, m, fill, size=4.35):
    return dict(color=c, marker=m, ms=size, mec=c if not fill else 'white',
                mfc=c if fill else 'white', mew=.95 if not fill else .44)


def symbol(label, c, m, fill=True, ls='none'):
    return Line2D([], [], **marker(c, m, fill, 4.65), linestyle=ls, lw=1.08, label=label)


def save(fig, out, name, title):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for text in fig.findobj(matplotlib.text.Text):
        if text.get_visible() and text.get_text().strip():
            box = text.get_window_extent(renderer)
            if box.width == 0 or box.height == 0:
                continue
            check(box.x0 >= -.5 and box.x1 <= fig.bbox.x1+.5 and box.y0 >= -.5 and
                  box.y1 <= fig.bbox.y1+.5, 'clipped text', text.get_text(), box)
    fig.savefig(out / (name + '.pdf'), facecolor='white', metadata={'Title':title, 'Creator':'Matplotlib'})
    plt.close(fig)


def field_figure(out, data):
    fig = plt.figure(figsize=(160/25.4, 164/25.4), facecolor='white')
    headings = ('Pre-salt', 'Days 0–2', 'Days 3–5', 'Day ≥6')
    layouts = [((-.037, .493), [0,.2,.4], 1),
               ((-.286,.081), [-.2,-.1,0], 1),
               ((-.006,.036), [0,.01,.02,.03], 2),
               ((-.22,.207), [-.2,-.1,0,.1,.2], 1)]
    styles = [('B_gain','Background B',blue,'D',True,'-',4.0),
              ('mid_gain','Midpoint',orange,'s',False,(0,(3.5,1.9)),4.0),
              ('uniform_gain','Uniform probes',teal,'o',True,'-',4.4)]
    fig.legend(handles=[symbol(label, c, m, fill, ls) for _,label,c,m,fill,ls,_ in styles],
               loc='upper center', bbox_to_anchor=(.535,.997), ncols=3, handlelength=2.15,
               columnspacing=2.8, fontsize=7.8)
    for i, phase in enumerate(PHASES):
        lim, ticks, precision = layouts[i]
        for j, design in enumerate(DESIGNS):
            ax = fig.add_axes([.122+j*.478, .781-i*.229, .38, .136])
            lab = ('Cross-hole','Single-hole')[j]
            head(ax, 'abcdefgh'[2*i+j], lab + '  ·  ' + headings[i], 1.053)
            items = [one(data, design=design, phase=phase, budget=b) for b in BUDGETS]
            ax.set_xlim(-.41,4.41)
            ax.set_ylim(*lim)
            ax.grid(axis='y')
            ax.axhline(0, color=dark, lw=.77, zorder=1)
            ax.set_xticks(range(5), ['1','4','12','32','All'])
            ax.set_yticks(ticks, [fmt(v,precision).rstrip('0').rstrip('.') if v else '0' for v in ticks])
            ax.tick_params(axis='both', pad=2.15)
            for k, (name, _, c, m, fill, ls, size) in enumerate(styles):
                ys = [t[name] for t in items]
                check(min(ys) > lim[0]+.045*(lim[1]-lim[0]) and
                      max(ys) < lim[1]-.045*(lim[1]-lim[0]), 'field data at margin',phase,design,name)
                ax.plot(np.arange(5)+(-.053,.053,0)[k], ys, **marker(c,m,fill,size),
                        ls=ls, lw=1.03, zorder=3+k)
            ax.add_patch(Rectangle((0,-.399),1,.171,transform=ax.transAxes,clip_on=False,
                                   fc=light, ec='none', zorder=-10))
            ax.text(-.021,-.313,'Ranked',ha='right',va='center',color=dark,
                    fontsize=6.8, weight='bold',transform=ax.transAxes)
            for k,item in enumerate(items):
                ax.text(k,-.313,fmt(item['ranked']),ha='center',va='center',
                        fontsize=7.0,transform=ax.get_xaxis_transform())
    fig.text(.019,.493,'Comparator MAE − ranked MAE (scaled log units)',
             rotation=90,ha='center',va='center',fontsize=8.2)
    fig.text(.55,.008,'Number of probes',ha='center',va='bottom',fontsize=8.1)
    save(fig,out,'SI_probe_budget','Cape Cod field contrasts: ranked probe decisions by phase and budget')


def nonlinear_figure(out, screens, bodies):
    fig = plt.figure(figsize=(160/25.4, 116/25.4), facecolor='white')
    left = fig.add_axes([.164,.619,.364,.277])
    right = fig.add_axes([.588,.619,.38,.277])
    low = [fig.add_axes([.111+.474*j,.122,.383,.304]) for j in range(2)]
    head(left,'a','Screen discrimination',1.18)
    head(right,'b','Screen prediction',1.18)
    legends = [[symbol('Fitted',teal,'o'),symbol('Known means',purple,'o',False)],
               [symbol('Background B',blue,'D'),symbol('Midpoint',orange,'s',False)]]
    for ax, keys in zip((left,right),legends):
        ax.legend(handles=keys,ncols=2,loc='lower center',bbox_to_anchor=(.5,1.017),
                  borderaxespad=0,handlelength=1.0,columnspacing=1.45,fontsize=7.2)
        ax.set_ylim(3.53,-.53)
        ax.axhspan(1.5,3.53,color=light,lw=0,zorder=-10)
        ax.grid(axis='x')
        ax.spines.left.set_visible(False)
        ax.tick_params(axis='y',length=0,pad=4)
    left.set_yticks(range(4),['Weak, cross','Weak, single','Strong, cross','Strong, single'])
    right.set_yticks(range(4),['']*4)
    left.set_xlim(55,110)
    left.set_xticks([60,70,80,90,100])
    left.set_xlabel('Correct side (%)',labelpad=2)
    right.set_xlim(-.024,.178)
    right.set_xticks([0,.05,.10,.15],['0','0.05','0.10','0.15'])
    right.set_xlabel('Comparator MAE − ranked MAE',labelpad=2)
    for j,t in enumerate(screens):
        for ax, names, markers, digits in [
           (left,('fitted_correct_pct','known_correct_pct'),((teal,'o',True),(purple,'o',False)),2),
           (right,('mid_gain','B_gain'),((orange,'s',False),(blue,'D',True)),3)]:
            a,b = [t[k] for k in names]
            ax.plot([a,b],[j,j],color=slate,lw=1.03,zorder=3)
            for x,style in zip((a,b), markers):
                ax.plot(x,j,ls='none',**marker(*style,4.6),zorder=4)
            for x,d,align in [(a,-4.1,'right'),(b,4.1,'left')]:
                ax.annotate(fmt(x,digits),xy=(x,j),xytext=(d,0),textcoords='offset points',
                            ha=align,va='center',fontsize=7.0,zorder=5)
    for j,(ax,design) in enumerate(zip(low, DESIGNS)):
        head(ax,'cd'[j], 'Static bodies  ·  ' + ('Cross-hole','Single-hole')[j],1.073)
        subset = [row for row in bodies if row['design']==design]
        xs = np.array([r['x_m'] for r in subset])
        check(np.array_equal(xs, BODY_X), 'short-body order')
        ax.set_xlim(.8,13.2)
        ax.set_ylim(-.26,.126)
        ax.set_yticks([-.2,-.1,0,.1],['−0.2','−0.1','0','0.1'])
        ax.set_xticks(xs, ['2','4.5','7','9.5','12'])
        ax.set_xlabel('Body centre x (m)',labelpad=3)
        ax.axvspan(5.9,8.1,facecolor=light,lw=0,zorder=-10)
        ax.grid(axis='y')
        ax.axhline(0,color=dark,lw=.78,zorder=2)
        for key,c,dx in [('B_gain',blue,-.405),('mid_gain',orange,.405)]:
            ys = [r[key] for r in subset]
            ax.bar(xs+dx,ys,width=.74,fc=c,ec='none',zorder=3)
            val = ys[2]
            ax.annotate(fmt(val),xy=(7+dx,val),xytext=(-2.5 if dx<0 else 2.5,-2.5),
                        textcoords='offset points',ha='right' if dx<0 else 'left',va='top',
                        fontsize=7.05,weight='bold',color=c)
            if j == 0 and key == 'mid_gain':
                ax.annotate(fmt(ys[3]),xy=(xs[3]+dx,ys[3]),xytext=(1.5,-2.5),
                            textcoords='offset points',ha='left',va='top',
                            fontsize=7.05,color=c)
    low[0].set_ylabel('Comparator MAE − ranked MAE',fontsize=7.6,labelpad=3.8)
    save(fig,out,'SI_nonlinear_stress','Static nonlinear controls: discrimination versus prediction')


def main(out):
    folder = (HERE / out).resolve()
    check(folder.parent == HERE and not folder.exists(),'choose a fresh local output directory')
    sources = manifest()
    data = field()
    screens, bodies = nonlinear()
    folder.mkdir()
    write(folder/'sources.csv',sources)
    write(folder/'field_data.csv',data)
    write(folder/'screen_data.csv',screens)
    write(folder/'body_data.csv',bodies)
    field_figure(folder,data)
    nonlinear_figure(folder,screens,bodies)
    check(sources == manifest(), 'source changed during plotting')
    info = dict(python=sys.version.split()[0],matplotlib=matplotlib.__version__,numpy=np.__version__,
                scripts={f:digest(HERE/f) for f in ('plot_data.py','figures.py')},
                files={p.name:digest(p) for p in sorted(folder.iterdir())})
    (folder/'figures.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf8',newline='\n')
    print('PASS: 40 budget rows, 4 screen rows, 10 body rows; source files unchanged.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',default='reproduced')
    main(parser.parse_args().out)
