"""Read-only audit of Maryland field clocks, coverage and manuscript tables.

Before fitting, from the package root (standard library only):
  python -B q1/bridge_md/si_read/verify_si.py --clocks-only
After the existing Maryland replay in MD-new (NumPy; no new optimization):
  python -B q1/bridge_md/si_read/verify_si.py --q1 MD-new/q1
--production adds local author-only preview and legacy-audit checks.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from hashlib import sha256
from math import dist, isfinite, log, pi
from pathlib import Path
from statistics import median
import csv
import json
import re

HERE = Path(__file__).resolve().parent
WINDOWS = [3,4,5,9,10,11,12]


def need(condition, message):
    if not condition:
        raise ValueError(message)


def read(file):
    with file.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def clock_check():
    """Read clocks and settings, not electrical outcomes. Keep missing times missing."""
    p = COV/'chronology'
    source = {r['name']:r for r in read(p/'provenance.csv')}
    seed = ROOT/'bridge_md/seed/data/raw'
    def checked(name):
        f = seed/name
        need(sha256(f.read_bytes()).hexdigest()==source[name]['sha256'], 'bad original '+name)
        return f
    notes = checked('3D tl ERI.txt').read_bytes()
    need(all(t in notes for t in (b'16:14',b'240 g of NaBr',b'110 L',b'1.5 and 2.0 m',
                                  b'11 hrs',b'122 mm',b'no measurable rainfall')), 'source note')
    need(b'June 22' in checked('tracer notes.txt').read_bytes(),'sampling note')
    rows = read(p/'scan_clocks.csv')
    settings = []
    for i,r in enumerate(rows,1):
        rec = read(checked(f't{i:02}.csv'))
        times = [x['Date'].strip() for x in rec]
        bare = [j for j,t in enumerate(times) if ':' not in t]
        need(bare==([3712,3713,3714] if i==5 else []), 'date-only index')
        if bare:
            need(times[3711:3716]==['6/20/2022 23:59']+['6/21/2022']*3+['6/21/2022 0:00'],
                 'S05 midnight bracketing')
        dt = [datetime.strptime(t,'%m/%d/%Y %H:%M') for t in times if ':' in t]
        inst = Counter(x['Time'] for x in rec)
        settings.append(set(inst))
        vals = [f't{i:02}',min(dt).isoformat(),max(dt).isoformat(),str(len(rec)),str(len(bare)),
                ';'.join(f'{k}:{inst[k]}' for k in sorted(inst))]
        need(list(r.values())==vals and len(rec)==5174,'survey clock '+r['scan'])
    need([i for i in range(2,13) if len(set.union(*settings[i-2:i+1]))==1]==WINDOWS,
         'uniform settings')
    need(settings==[{'250'}]+[{'150'}]*5+[{'250','500'}]+[{'200'}]*6,'instrument settings')
    need(rows[0]['first']=='2022-06-20T16:14:00' and rows[0]['last']=='2022-06-20T17:25:00'
         and rows[5]['first']=='2022-06-21T01:37:00' and rows[5]['last']=='2022-06-21T02:21:00'
         and rows[-1]['first']=='2022-06-23T08:15:00','ambiguous starts')
    print('13 raw files: 67,262 rows; Date gives clocks, Time gives settings. S05: 3 date-only rows.')
    print('S01 precedes injection; none of the 7 primary windows uses S01. S07 mixes settings.')
    print('S06 21 Jun 01:37-02:21; S13 starts 23 Jun 08:15 (outside reported dry interval).')


def table(pattern):
    return [[v.strip().replace(r'\(', '').replace(r'\)', '') for v in line.rstrip('\\').split('&')]
            for line in TEX.splitlines() if re.match(pattern, line)]


def source_audit(name, origin):
    check = (HERE/(name+'-check.json')).read_bytes()
    need(check == (origin/'audit.json').read_bytes(), name+' legacy audit drift')
    d = json.loads(check)
    for f, field in [('audit.py', 'audit_sha256'), (name+'.tex', 'tex_sha256')]:
        need(sha256((origin/f).read_bytes()).hexdigest() == d[field], f+' drift')
    return d


def hydrology():
    p = COV/'chronology'
    scans = {int(r['scan'][1:]): r for r in read(p/'scan_clocks.csv')}
    timeline = read(p/'timeline.csv')
    obs = read(p/'observations.csv')
    parse = datetime.fromisoformat
    need(len(scans) == 13 and len(obs) == 3054, 'source counts')
    need(all(parse(r['clock'])-parse(r['logger_clock']) == timedelta(hours=1)
             for r in obs if r['station'].startswith('TDR')), 'TDR offset')
    def samples(scan, site, shift=0, clock='clock'):
        s = scans[scan]
        lo = parse(s['first']) + timedelta(minutes=shift)
        hi = parse(s['last']) + timedelta(minutes=shift+1)
        return [(float(r['value']), r['flag']) for r in obs
                if r['station']==site and lo <= parse(r[clock]) < hi]
    def level(scan, site, shift=0, clock='clock', clean=False):
        v = [x for x,f in samples(scan, site, shift, clock) if not (clean and f)]
        return median(v) if v else None
    def tdr(scan, clock):
        return median(level(scan, f'TDR{i}', clock=clock) for i in range(1,4))
    def delta(later, earlier):
        return None if later is None or earlier is None else later-earlier
    actual = table(r'^t\d\d &')
    need(len(actual)==7, 'table 1 rows')
    for e, row, source in zip(WINDOWS, actual, timeline, strict=True):
        a,b = e-1, e+1
        starts = [parse(scans[i]['first']).strftime('%d %H:%M') for i in (a,b)]
        water = [delta(level(b,'WMD'+str(i)),level(a,'WMD'+str(i))) for i in range(1,4)]
        moist = [tdr(b,k)-tdr(a,k) for k in ('clock','logger_clock')]
        want = [f't{e:02}',f'S{a:02}--S{b:02}', *starts]
        want += ['--' if x is None else f'{x:+.3f}' for x in water]
        want += ['0.0000' if abs(x)<.00005 else f'{x:+.4f}' for x in moist]
        need(row==want, ('table 1', row, want))
        keys = ['delta_WMD'+str(i)+'_m' for i in range(1,4)]
        keys += ['delta_tdr_'+k+'_m3_m3' for k in ('workbook','logger')]
        need(source['label']==want[0] and
             all(source[k]==('' if v is None else f'{v:.6f}')
                 for k,v in zip(keys,water+moist,strict=True)), 'timeline rounded values')
    w1,w4 = samples(2,'WMD1'),samples(8,'WMD4')
    need(len(w1)==9 and sum(bool(f) for x,f in w1)==2, 'S02 WMD1 flags')
    need(len(w4)==6 and sum('nonpositive_pressure_column' in f for x,f in w4)==3,
         'S08 WMD4 flags')
    need(all(not samples(e,'WMD'+str(j)) for j in range(1,5) for e in (1,12,13)),
         'S01/S12/S13 missing wells')
    fall = level(2,'WMD1',clean=True)-level(4,'WMD1')
    need(f'{fall:.3f}'=='0.873' and '0.861 to 0.873' in WORDS, 'flagged fall')
    changes = [[level(10,s,m)-level(8,s,m) for m in (-30,0,30)] for s in ('WMD1','WMD2','WMD3')]
    bounds = [(round(min(v),3),round(max(v),3)) for v in changes]
    need(bounds==[(.570,.598),(.703,.727),(.295,.449)], 'time-shift sensitivity')
    print('Timeline: 7 x 9 cells match; 6 missing well deltas; 2 alternative TDR clocks.')
    print('No WMD observations at S01/S12/S13. TDR workbook = logger + 1 h (same observations).')
    print('TDR changes, workbook/logger: t09 %s / %s; t12 %s / %s.'%
          (*actual[3][-2:],*actual[6][-2:]))
    print('WMD1 clean S02-S04 fall: %.3f m; S08-S10 shifted ranges (m):'%fall, bounds)


def raw_rows(file):
    with file.open(encoding='utf-8-sig',newline='') as f:
        rdr = csv.DictReader(f)
        rdr.fieldnames = [k.strip() for k in rdr.fieldnames]
        return list(rdr)


def raw_panel():
    coords = raw_rows(RAW/'ERI Electrode position.csv')
    xy = [(round(float(r['x'])-441017.310,3),round(float(r['y'])-4228626.154,3))
          for r in coords]
    np.testing.assert_array_equal(xy,G['xy'])
    mesh = {r['pair_key']:r for r in read(STUDY/'results/mesh_filter.csv')}
    first = None
    readings = {}
    for e in range(1,14):
        rows = raw_rows(RAW/f't{e:02}.csv')
        positions = [tuple(int(r[f'Spa.{i}'])-1 for i in range(1,5)) for r in rows]
        first = first or positions
        need(len(rows)==5174 and positions==first,'survey geometry')
        readings[e] = [(float(r['Vp'] or 'nan'),float(r['In'] or 'nan')) for r in rows]
    layout = defaultdict(list)
    for i,(a,b,m,n) in enumerate(first):
        p,t = sorted((a,b)),sorted((m,n))
        pair = tuple(sum(sorted([p,t]),[]))
        layout[pair].append((i,p<t,1 if (b-a)*(n-m)>0 else -1))
    simple = {q:r for q,r in layout.items() if len(r)==2 and r[0][1]!=r[1][1]}
    need(len(simple)==2347 and len(layout)==2535,'raw reciprocal grouping')
    obs = np.full((14,2347),np.nan)
    for j,(q,key) in enumerate(zip(G['abmn'],G['keys'],strict=True)):
        a,b,m,n = (xy[i] for i in q)
        terms = np.array([1/dist(a,m),-1/dist(a,n),-1/dist(b,m),1/dist(b,n)])
        h,eta = terms.sum()/(2*pi), abs(terms.sum())/sum(abs(terms))
        ref = mesh[key]
        need(abs(float(ref['unit_halfspace'])-h)<1e-12 and
             abs(float(ref['cancellation'])-eta)<1e-12,'analytic geometry')
        if eta<.01 or float(ref['uncorrected_relative_error'])>.25:
            continue
        for e,vals in readings.items():
            seen = []
            for i,rev,sign in simple[tuple(q)]:
                v,amp = vals[i]
                if isfinite(v) and isfinite(amp) and amp>=1 and abs(v)>=1 and v*sign*h>0:
                    seen.append(log(abs(v/amp)))
            if len(seen)==2:
                obs[e,j] = 50*sum(seen)
    y = {e:obs[e+1]-obs[e-1] for e in WINDOWS}
    usable = {e:np.isfinite(v) for e,v in y.items()}
    common = np.logical_and.reduce(list(usable.values()))
    np.testing.assert_array_equal(G['eligible'],[common,usable[3],usable[9]])
    masks = [int(usable[e].sum()) for e in WINDOWS]
    need(masks==[1932,1892,1950,1947,1948,1889,1896] and int(common.sum())==1810,
         'mask counts')
    need(np.isfinite(obs[11]-obs[1]).sum()==1949,'independent chemistry mask')
    labels = npz(COV/'fits/labels.npz')
    for j,(name,windows) in enumerate(POPS.items()):
        good = G['eligible'][j]
        for saved,e in zip(labels[name],windows,strict=True):
            np.testing.assert_allclose(saved[good],y[e][good],rtol=0,atol=1e-9)
    pred = read(ROOT/'challenge/full/predictions.csv')
    by = defaultdict(list)
    lookup = {k:i for i,k in enumerate(G['keys'])}
    for r in pred:
        e = int(r['epoch'][1:])
        i = lookup[r['pair_key']]
        f = int(r['fold'])
        need(G['folds'][i]==f and abs(y[e][i]-float(r['observed']))<1e-9,'prediction target')
        by[r['population'],e,f].append((i,abs(float(r['B'])-y[e][i]),abs(float(r['K'])-y[e][i])))
    outputs = []
    for j,(name,windows) in enumerate(POPS.items()):
        pop = 'intersection' if name=='common' else 'endpoints'
        for e in windows:
            md = []
            for f in range(1,6):
                ix,b,k = zip(*by[pop,e,f])
                np.testing.assert_array_equal(sorted(ix),np.flatnonzero(G['eligible'][j] & (G['folds']==f)))
                md.append((median(b),median(k)))
            B,K = np.mean(md,axis=0)
            if j==0 and e in (3,4,5,9):
                outputs.append(f'{100*(1-K/B):.2f}')
    need(outputs==re.findall(r'(\d+\.\d+)\\%',TEX),('all-key gains',outputs))
    print('Raw reciprocal keys and labels:', masks, '; common = 1810; S01/S11 = 1949.')
    print('All %d saved prediction targets match; mean fold B-to-K reductions (%%):'%len(pred),outputs)


def mask_check():
    sizes,validation,near = [],[],[]
    for pop in POPS:
        for k in range(1,6):
            d = npz(COV/f'frozen/{pop}_{k}.npz')
            s = npz(COV/f'location/inputs/{pop}_{k}.npz')
            keep = np.unpackbits(d['keep'],axis=1,count=len(d['tr'])).astype(bool)
            need(len(keep)==1538 and keep[0].all() and (keep.sum(1)[1:]==len(s['outer_N'])).all(),
                 'matched counts')
            np.testing.assert_array_equal(d['tr'],s['outer_T'])
            np.testing.assert_array_equal(d['tr'][keep[1]],s['outer_N'])
            np.testing.assert_array_equal(d['te'],s['outer_V'])
            np.testing.assert_array_equal(np.sort(d['selected_candidate']),
                                          np.sort(np.argsort(d['candidate_rms'])[:512]))
            need(len(d['candidate_rms'])==2048 and d['imbalance'].shape==(1538,10),'D fields')
            trq = G['abmn'][d['tr']]
            active = np.zeros((512,96),dtype=bool)
            rr,cc = np.nonzero(keep[1026:])
            active[rr[:,None],trq[cc]] = True
            need(np.all(active.sum(axis=1)==len(np.unique(trq[keep[1]]))),'D active IDs')
            np.testing.assert_array_equal(active[:,trq].all(axis=2),keep[1026:])
            if pop=='common':
                validation.extend(len(s[key]) for key in s if key.startswith('inner') and key.endswith('_V'))
                sizes.append((len(s['outer_T']),len(s['outer_N']),len(s['outer_V'])))
                near.extend(active[:,G['near']].sum(axis=1))
    need(sizes==[(1058,389,87),(1085,335,178),(859,280,59),(749,340,73),(640,221,194)],
         ('training sizes',sizes))
    need((min(validation),max(validation))==(44,161) and round(np.mean(near),2)==11.23,
         'validation or near contacts')
    print('All 15 mask banks match; common (T, N, test) counts:',sizes)
    print('Inner far validation: 44-161. Common D mean near contacts: %.2f.'%np.mean(near))


def coverage():
    a = (source_audit('coverage',COV/'si') if args.production else
         json.loads((COV/'si/audit.json').read_bytes()))
    need(a['irls_refits']==810 and a['recomputed_predictions']==33368448,'legacy checks')
    contrasts = {(r['population'],r['epoch'],r['policy']):r
                 for r in read(COV/'location/results/contrasts.csv') if r['metric']=='mdae'}
    fresh = recompute(ROOT)
    need(len(fresh)==18,'rescored rows')
    if args.production:
        recorded = read(HERE/'far_e5.csv')
        need(recorded==[{k:str(v) for k,v in r.items()} for r in fresh],'rescored CSV')
    scores = {(r['population'],r['window'],r['omit_5']):r for r in fresh}
    table2 = table(r'^(Common|Endpoint) t\d\d &')
    need(len(table2)==9 and len(set(r[0] for r in table2))==9,'table 2 rows')
    for label,*values in table2:
        epoch = label.split()[1]
        pop = 'common' if label.startswith('Common') else 'endpoint'+epoch[1:]
        r = scores[pop,epoch,0]
        d = contrasts[pop,epoch,'scaled']
        g = a['independent_signed_gains'][label][:6]
        np.testing.assert_allclose(g[:3],[r[x] for x in ('G_T','G_Nfixed','G_Nscaled')],atol=1e-11,rtol=0)
        lp = [r['delta_L_scaled'],r['delta_P_scaled']]
        np.testing.assert_allclose(lp,[float(d[x]) for x in ('delta_local','delta_premium')],
                                   atol=1e-11,rtol=0)
        want = [f'{v:.4f}' for v in g+lp]
        need(values==want,(label,values,want))
    fixed = contrasts['common','t04','fixed']
    need(round(float(fixed['B_full_minus_near']),4)==.1610 and
         round(float(fixed['K_full_minus_near']),4)==-.0329, 't04 fixed component signs')
    effects = []
    for e in ('t03','t04','t09'):
        r,s = [scores['common',e,i] for i in (0,1)]
        need((r['e5_all'],r['e5_far'],r['n_score'],s['n_score'])==(456,150,591,441),'E5 counts')
        effects.append((round(float(r['delta_G_scaled']),4),round(float(s['delta_G_scaled']),4)))
    need(effects==[(.2294,.3102),(.1749,.2358),(-.0903,.0620)],'E5 effects')
    need(all(f'{x:.4f}' in WORDS.split(r'\paragraph{Electrode 5.}')[1] for pair in effects for x in pair),
         'E5 values in prose')
    need((scores['endpoint03','t03',0]['n_score'],scores['endpoint09','t09',0]['n_score'])==(638,649),
         'endpoint distant masks')
    print('Table 2: 72 numeric cells match; 18 rescoring rows recomputed.')
    print('E5, T minus scaled N gains, all far / far without E5:', effects)


def chemistry():
    p = ROOT/'chemistry'
    positive = ['MP1','MP2','MP3','MP6','MP9']
    if args.production:
        src = source_audit('chemistry',p/'si')
        need(src['positives']==positive and src['stations_checked']==60,'chemistry stations')
        need(src['MP6_to_MP4_m']<.00002 and round(src['MP6_to_MP6_m'],2)==1.90,'coordinate linkage')
    stations = read(p/'tables/chem_targets.csv')
    need(len(stations)==15 and [r['mp_id'] for r in stations if r['detected_map']=='1']==positive,
         'detection labels')
    scores = {r['mp_id']:float(r['score']) for r in read(p/'transfer/scored/station_scores.csv')
              if (r['interval'],r['model'],r['method'],r['aggregation'])==
              ('t01_t11','background','trilinear','mean')}
    need(len(scores)==15,'scores')
    for link,expected in [('map',(0,0,4,2,44,50)),('xy',(2,2,4,8,46,50)),('agreed',(0,0,2,2,33,36))]:
        key = 'detected_'+link
        pairs = [(a,b) for a in stations for b in stations if a[key]=='1' and b[key]=='0']
        def tally(same):
            selected = [(a,b) for a,b in pairs if not same or a['row_to_ditch']==b['row_to_ditch']]
            def credit(x,y):
                return int(x>y)+.5*int(x==y)
            field = sum(credit(scores[a['mp_id']],scores[b['mp_id']]) for a,b in selected)
            dist = sum(credit(float(b['distance_to_injection_m']),float(a['distance_to_injection_m']))
                       for a,b in selected)
            return (field,dist,len(selected))
        need(tally(True)+tally(False)==expected,'chemistry pair ranks: '+link)
    need(re.findall(r'\b\d+/\d+\b',WORDS.split(r'\paragraph{Bromide detections.}')[1])==
         ['0/4','2/50','44/50','2/4','0/2'],'chemistry prose')
    iv = read(ROOT/'chemistry/models/intervals.csv')[0]
    need([iv[k] for k in ('interval','eligible','left_time_setting','right_time_setting')]==
         ['t01_t11','1949','250','200'],'chemistry comparison')
    print('S01/S11: 5 mapped detections, 15 stations, 3 linkages; pair ranks match. Not t11.')


def render():
    import pymupdf
    need(TEX.count(r'\subsection{')==1 and TEX.count(r'\begin{table}')==2 and
         TEX.count(r'\begin{figure}')==0,'SI shape')
    for name,mm in [('preview',160),('narrow',135)]:
        logtext = (HERE/(name+'.log')).read_text(encoding='utf8')
        need(not re.search('Overfull|Underfull|Warning|Undefined control|Missing character',logtext),
             name+' TeX warnings')
        with pymupdf.open(HERE/(name+'.pdf')) as doc:
            need(len(doc)==3,'preview page count')
            pages = [' '.join(page.get_text().split()) for page in doc]
            need('Table S1:' in pages[0] and 'distance mask.' in pages[0] and
                 pages[1].startswith('Table S2:') and 'Bromide detections.' in pages[1] and
                 pages[2].startswith('References') and '??' not in ' '.join(pages), name+' content')
            for page in doc:
                margin = (page.rect.width-mm*72/25.4)/2
                for x0,y0,x1,y1,*_ in page.get_text('words'):
                    need(margin-1<x0<x1<page.rect.width-margin+1 and 0<y0<y1<page.rect.height,
                         (name,page.number,x0,x1,margin))
        print('%s: %d mm, two body pages plus references; TeX and PDF geometry clear.'%(name,mm))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--q1',type=Path,default=HERE.parents[1],help='package or replay q1 directory')
    p.add_argument('--tex',type=Path,default=HERE/'maryland.tex',help='compact SI source')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--clocks-only',action='store_true',help='read only original clock fields and hydrological extract')
    mode.add_argument('--production',action='store_true',help='check local author-only previews and audit logs')
    args = p.parse_args()
    ROOT = args.q1.resolve()
    STUDY = ROOT.parent/'ert_stage2'
    RAW = STUDY/'data/raw'
    COV = ROOT/'coverage'
    TEX = args.tex.read_text(encoding='utf8')
    WORDS = ' '.join(TEX.split())
    clock_check()
    hydrology()
    if args.clocks_only:
        print('PASS: Maryland raw clocks and water observations; no fit data accessed.')
        raise SystemExit(0)
    import numpy as np
    from far_e5 import POPS, npz, recompute
    G = npz(COV/'frozen/geometry.npz')
    raw_panel()
    mask_check()
    coverage()
    chemistry()
    if args.production:
        render()
        for f in ['maryland.tex','far_e5.py','far_e5.csv','preview.pdf','narrow.pdf']:
            buf = (HERE/f).read_bytes()
            print(f,len(buf),sha256(buf).hexdigest())
    print('PASS: compact Maryland subsection.')

