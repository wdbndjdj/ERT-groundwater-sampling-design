"""Verify PDF coordinates directly against the published plot tables, offline."""
import argparse
from collections import Counter
import re
import pymupdf
from plot_data import HERE, check, digest, json, read


def color(rgb):
    return ''.join('%02x' % round(x*255) for x in rgb) if rgb else None


def geometry(doc, size):
    check(len(doc) == 1, 'page count')
    page = doc[0]
    w,h = page.rect.width, page.rect.height
    check(abs(w * 25.4 / 72 - 160) < .001 and abs(h * 25.4 / 72 - size) < .001, 'millimetres')
    check(not page.get_images(full=True), 'raster image')
    fonts = page.get_fonts()
    check(len(fonts) >= 2 and all(f[1]=='ttf' and f[2]=='Type0' and 'DejaVuSans' in f[3] and
          len(doc.extract_font(f[0])[-1]) > 1000 for f in fonts), 'embedded fonts')
    paths = page.get_drawings()
    axes = [p['rect'] for p in paths if p['type']=='f' and color(p['fill'])=='ffffff' and
            100 < p['rect'].width < w*.8 and p['rect'].height > 50]
    return page, paths, axes


def centre(p, axis):
    r = p['rect']
    return ((r.x0+r.x1)/2,(r.y0+r.y1)/2)[axis]


def scale(paths, ax, axis, values):
    ticks = []
    for p in paths:
        b = p['rect']
        if p['type'] == 'fs' and color(p['fill']) == '3c5362':
            if axis == 0 and abs(b.y0-ax.y1)<.001 and b.width<.001 and ax.x0 < b.x0 < ax.x1:
                ticks.append(b.x0)
            if axis == 1 and abs(b.x1-ax.x0)<.001 and b.height<.001 and ax.y0 < b.y0 < ax.y1:
                ticks.append(b.y0)
    ticks.sort(reverse=axis==1)
    check(len(ticks)==len(values),'tick count',ticks,values)
    a = (values[-1]-values[0]) / (ticks[-1]-ticks[0])
    convert = lambda pos: a * (pos-ticks[0]) + values[0]
    check(max(abs(convert(pos)-v) for pos,v in zip(ticks,values)) < 5.e-5, 'tick mapping')
    return convert


def marks(paths, ax, hue):
    return [p for p in paths if p['type']=='fs' and
            hue in (color(p['fill']),color(p['color'])) and p['rect'] in ax]


def field(folder):
    data = read(folder/'field_data.csv')
    with pymupdf.open(folder/'SI_probe_budget.pdf') as doc:
        page,paths,axes = geometry(doc,164)
        check(len(axes) == 8 and len(data) == 40,'field panel count')
        text = page.get_text().replace('−','-')
        labels = re.findall(r'(?<!\d)\d\.\d{3}(?!\d)',text)
        check(labels == [f"{float(r['ranked']):.3f}" for r in data],'ranked MAE labels')
        discrepancies = []
        for k,ax in enumerate(axes):
            group = data[k*5:(k+1)*5]
            check([r['budget'] for r in group] == ['1','4','12','32','all'], 'budget order')
            convert = scale(paths,ax,1,([0,.2,.4],[-.2,-.1,0],[0,.01,.02,.03],[-.2,-.1,0,.1,.2])[k//2])
            budget = scale(paths,ax,0,list(range(5)))
            for hue,key,dx in [('28649c','B',-.053),('bf521e','midpoint',.053),('007967','uniform',0.)]:
                points = marks(paths,ax,hue)
                check(len(points) == 5,'marker count',k,hue)
                for j,(p,r) in enumerate(zip(points,group)):
                    check(abs(budget(centre(p,0)) - (j+dx)) < 1e-5,'budget coordinate')
                    delta = float(r[key]) - float(r['ranked'])
                    discrepancies.append(abs(delta-convert(centre(p,1))))
        check(len(discrepancies)==120 and max(discrepancies)<1e-6,'field vector coordinates')
        return dict(paths=len(paths), markers=len(discrepancies), max_MAE_coordinate_error=max(discrepancies),
                    verified_absolute_MAEs=len(labels), fonts='embedded TrueType', raster_objects=0)


def synthetic(folder):
    screens,bodies = [read(folder/(k+'_data.csv')) for k in ('screen','body')]
    with pymupdf.open(folder/'SI_nonlinear_stress.pdf') as doc:
        page, paths, axes = geometry(doc,116)
        check(len(axes)==4 and len(screens)==4 and len(bodies)==10, 'simulation dimensions')
        seen = page.get_text().replace('−','-').splitlines()
        displayed = Counter(row.strip() for row in seen)
        expected = []
        prob, gain, bars = [], [], []
        for i,(ticks,spec) in enumerate([([60,70,80,90,100],
                [('007967','fitted_correct_pct'),('6e4884','known_correct_pct')]),
                ([0,.05,.10,.15],[('bf521e','mid_gain'),('28649c','B_gain')])]):
            convert = scale(paths,axes[i],0,ticks)
            for hue,field in spec:
                points = marks(paths,axes[i],hue)
                check(len(points)==4,'screen count',field,len(points))
                for p,row in zip(points,screens):
                    actual = convert(centre(p,0))
                    target = float(row[field])
                    (prob if i==0 else gain).append(abs(target-actual))
                    expected.append(format(target,'.2f' if i==0 else '.3f'))
        for i,ax in enumerate(axes[2:]):
            convert = scale(paths,ax,1,[-.2,-.1,0,.1])
            pos = scale(paths,ax,0,[2,4.5,7,9.5,12])
            for hue,field,dx in [('28649c','B_gain',-.405),('bf521e','mid_gain',.405)]:
                rects = [p for p in paths if p['type']=='f' and color(p['fill'])==hue and p['rect'] in ax]
                check(len(rects)==5,'body count',hue)
                for p,row in zip(rects,bodies[5*i:5*i+5]):
                    check(abs(pos(centre(p,0))-float(row['x_m'])-dx)<1.e-5,'body position')
                    ends = [convert(p['rect'].y0),convert(p['rect'].y1)]
                    check(min(map(abs, ends))<1.e-6,'bar baseline')
                    actual = max(ends,key=abs)
                    target = float(row[field])
                    bars.append(abs(actual-target))
                    if target<0:
                        expected.append(format(target,'.3f'))
        check(len(expected)==21 and not (Counter(expected)-displayed),'simulation labels')
        check(max(prob)<5e-5 and max(gain+bars)<1e-6,'simulation vector coordinates')
        return dict(paths=len(paths), markers=len(prob+gain), bars=len(bars), verified_labels=len(expected),
                 max_percentage_point_error=max(prob), max_MAE_coordinate_error=max(gain+bars),
                 fonts='embedded TrueType',raster_objects=0)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder',default='final')
    args = parser.parse_args()
    directory = HERE / args.folder
    info = json.loads((directory/'figures.json').read_text(encoding='utf8'))
    for file,sha in info['files'].items():
        check(sha==digest(directory/file),'figure hash',file)
    for file,sha in info['scripts'].items():
        check(sha==digest(HERE/file),'script hash',file)
    print('PASS field',json.dumps(field(directory)))
    print('PASS nonlinear',json.dumps(synthetic(directory)))
