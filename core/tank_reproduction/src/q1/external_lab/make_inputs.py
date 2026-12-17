"""Standardise Foster & Singha (2021) Experiment 3; no fitting, imputation, or time selection.

Run after get_hydro.py tank 3D_tank_well_and_electrode_locations.zip.
By default, only the 3 pinned transport input members may use public HTTP ranges;
--offline requires these members in the local range cache. The public source is
CC BY-NC 4.0; raw and standardised observation files are for internal research only.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
from collections import Counter
from datetime import timedelta
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from tank_tables import ANCHOR, EXCEL, DATA, RAW, SHA256, ensure, ert, simple, verify

DOI = '10.4211/hs.2a2ccab0b4ff4c9f9be97a9aff4f0b27'
PAPER = '10.1016/j.jconhyd.2021.103811'
N, Q = 1796, 165
MODEL = 'FlowTransportModels/dhdl_0.03/density_barriers/'
MODEL_SHA = {
    'gv4.dis': 'c1216e983630ca1f034a98be9cb33ecc2c2c04841371c94ba1fdb06119c29320',
    'gv4.wel': '30ca8fe56fab9ccbfdf29273ebc80e11f463e73c2bd07651b76be6ccecbc4e39',
    'gvmt4.ssm': '5c11e1bc4347835c1c050ac279b52da8973bf3e80426976fce5b27d2d157151e'
}


def write_csv(path, columns, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


def phase(seconds):
    return 'pre' if seconds < 0 else 'injection' if seconds < 72 * 3600 else 'post'


def timestamp(seconds):
    return (ANCHOR + timedelta(seconds=int(seconds))).isoformat()


def geometry(out, audit):
    G = simple('WELL_and')
    A = simple('Sequence2', 'Surface_Lines')
    H = simple('Sequence2', 'Finalized_Sequence')
    W = simple('Well_Coordinates')
    C = simple('Conductivity')
    stations = {r[5].strip().replace('Well #', 'W'): (round(r[8]/100, 10), round(r[9]/100, 10))
                for r in G[2:64]}
    ensure(len(stations) == len(W)-1 == len(C)-1 == 62, 'station index')
    station_rows = []
    for i, (x, y) in enumerate(W[1:], 1):
        name = C[i][0]
        ensure(math.dist(stations[name], (x/100, y/100)) < 1e-9, name)
        kind = 'well' if name.startswith('W') else 'corner' if name.startswith('Corner') else 'reservoir'
        station_rows.append((name, *stations[name], kind))
    write_csv(out/'wells.csv', 'well x_m y_m kind', station_rows)
    barriers = []
    for k in range(4):
        rows = G[2+4*k:6+4*k]
        ensure(all(r[10] == f'Impermeable Boundary #{k+1}' for r in rows), 'barrier')
        points = {(round(r[13]/100, 10), round(r[14]/100, 10)) for r in rows}
        xx, yy = map(set, zip(*points))
        ensure(len(points) == 4 and len(xx) == len(yy) == 2, points)
        barriers.append((k+1, min(xx), max(xx), min(yy), max(yy)))
    write_csv(out/'barriers.csv', 'barrier xmin_m xmax_m ymin_m ymax_m', barriers)
    old = {r[0]: r[1:4] for r in A[:92]}
    all_e = {}
    names = [3, 14, 20, 25, 19, 36]
    discrepancy = {}
    for r in G[2:]:
        for j in (15, 18):
            if not isinstance(r[j], str) or not r[j].strip().startswith('Electrode #'):
                continue
            i = int(r[j].split('#')[1])
            x, y = (round(z/100, 10) for z in r[j+1:j+3])
            ensure(i not in all_e, i)
            if j == 15:
                ensure(not 26 <= i <= 73, 'surface', i)
                line = 'A' if i <= 16 else 'B' if i <= 25 else 'C' if i <= 82 else 'D'
                kind, well, depth = 'surface', '', 0.0
            else:
                k = (i-26)//8
                top = (i-26) % 8 < 4
                ensure(r[21] == str(k+1)+('Top' if top else 'Bot') and r[25] == (-16 if top else -26), i, r[21:26])
                depth = -r[25]/100
                kind, well, line = 'embedded', 'W'+str(names[k]), ''
                ensure(abs(stations[well][0]-x) < 1e-9 and abs(stations[well][1]-y) < .11, well, i)
            dxy = round(math.dist((x, y), old[i][:2]), 10)
            if dxy > 1e-8:
                discrepancy[i] = dxy
            all_e[i] = (i, x, y, depth, kind, line, well, *old[i], dxy)
    ensure(set(all_e) == set(range(1, 93)), 'electrode ids')
    ensure(set(discrepancy) == set(range(26, 74)) | {3, 6, 87}, discrepancy)
    write_csv(out/'electrodes.csv',
              'electrode x_m y_m depth_m kind line well alternate_x_m alternate_y_m alternate_level_raw delta_xy_m',
              [all_e[i] for i in sorted(all_e)])
    seq, pairs, observed = [], set(), set()
    ensure(H[0][:5] == ('#', 'A', 'B', 'M', 'N'), H[0])
    for expected, (i, a, b, m, n, g) in enumerate(H[1:], 1):
        abmn = a, b, m, n
        attrs = {all_e[e][3:7] for e in abmn}
        ensure(i == expected and len(set(abmn)) == 4 and len(attrs) == 1, i, attrs)
        depth, kind, line, well = attrs.pop()
        ensure((g > 0) == (kind == 'embedded'), 'factor sign', i)
        observed.update(abmn)
        pairs.add((tuple(sorted((a, b))), tuple(sorted((m, n)))))
        dab = round(math.dist(all_e[a][1:3], all_e[b][1:3]), 10)
        dmn = round(math.dist(all_e[m][1:3], all_e[n][1:3]), 10)
        if well:
            for coord in (1, 2):
                centre = (all_e[m][coord] + all_e[n][coord]) / 2
                ensure(abs(centre - stations[well][coord-1]) < 1e-8, i, well)
        seq.append((i, *abmn, g, kind, line, well, depth, dab, dmn))
    ensure(len(seq) == len(pairs) == Q and observed == set(all_e), 'sequence')
    reciprocal = sum((mn, ab) in pairs for ab, mn in pairs)
    ensure(reciprocal == 0, 'reciprocal observations unexpected')
    write_csv(out/'sequence.csv', 'seq a b m n g_m kind line well depth_m ab_m mn_m', seq)
    audit['geometry'] = dict(physical_corner_dimensions_m=[4.2926, 2.4384, .36],
        coordinate_source='WELL_and_ELECTRODE_LOCATIONS_Updated_CESEP_AMAX_TANK_EXPERIMENTS.xlsx',
        coordinate_convention='m; x grows from UR to DR, y grows from Corner #1 to #4, depths positive below sand surface',
        wells_cross_checked=62, fluid_stations=58, surface_electrodes_used=44, surface_electrodes_article=45,
        embedded_electrodes=48, barriers_xy=4, sequence_kind_counts=Counter(r[6] for r in seq),
        sequence_line_counts=Counter(r[7] for r in seq if r[7]), reciprocal_count=reciprocal,
        alternate_xy_discrepant_ids=sorted(discrepancy),
        discrepant_surface_delta_xy_m={i:discrepancy[i] for i in (3, 6, 87)},
        max_delta_xy_m=max(discrepancy.values()),
        embedded_pair_spacings_m=sorted(set((r[-2], r[-1]) for r in seq if r[8])))
    return stations, seq, C


def fluid(out, audit, stations, C):
    rows, counts, flags = [], Counter(), []
    times = []
    ensure(len(C[0]) == 320, 'EC worksheet width')
    cols = [(2, .36), (4, .26), (8, .16)]
    for j in range(0, 320, 10):
        rnd = j//10+1
        for k in (0, 1, 2, 3, 4, 5, 8, 9):
            ensure(C[0][j+k].strip() == C[0][k].strip(), rnd, k, C[0][j+k])
        t = C[1][j+1]
        ensure(not times or t > times[-1], 'fluid chronology', rnd)
        times.append(t)
        for i, r in enumerate(C[1:59], 2):
            wi = r[j]
            ensure(wi == r[0] and r[j+1] == t and not wi.startswith('Corner'), i, j)
            for k, depth in cols:
                ec, temp = r[j+k:j+k+2]
                # Audit gross unit/range conflicts without replacing or deleting source values.
                f = []
                if ec is None: f.append('ec_missing')
                elif not 300 <= ec <= 2000: f.append('ec_check')
                if temp is None: f.append('temp_missing')
                elif not 0 <= temp <= 40: f.append('temp_check')
                if any(a.endswith('_check') for a in f): flags.append([rnd, wi, depth, ec, temp])
                kind = 'well' if wi.startswith('W') else 'reservoir'
                if ec is not None: counts[f'{kind}_{depth:.2f}m'] += 1
                rows.append((rnd, wi, *stations[wi], depth, t, ec, temp, kind, '|'.join(f), i, j+k+1))
    ensure(len(rows) == 5568 and sum(counts.values()) == 3887, 'EC', len(rows), counts)
    write_csv(out/'fec.csv',
              'round well x_m y_m depth_m t_h ec_us_cm temp_c kind qc source_row source_ec_column', rows)
    audit['fec'] = dict(rounds=len(times), times_h=times, station_depth_round_slots=len(rows),
        available_ec=sum(counts.values()), available_ec_by_kind_depth=counts,
        available_temp=sum(r[7] is not None for r in rows),
        gross_range_checks_round_well_depth_ec_temp=flags,
        exclusions='4 corner records or repeated labels per round; Arduino pair omitted. No EC/T imputation or correction.')


def acquisition(out, audit, seq):
    bgprof, profile = Counter(), Counter()
    bg = [tuple(v[k] for k in (b'A', b'K', b'L', b'V', b'Z')) for i, v in ert('Experiment_3_Background', bgprof)]
    ensure(len(bg) == 99*Q, 'background rows')
    arrays = {k: np.empty(N*Q, dtype=tp) for k, tp in
              [('relative_s', 'i4'), ('resistance_ohm', 'f8'), ('voltage_mv', 'f8'),
               ('current_ma', 'f8'), ('dev', 'f8'), ('channel', 'u1')]}
    epoch = int((ANCHOR - EXCEL).total_seconds())
    previous = None
    gaps, zero = [], []
    with gzip.GzipFile(str(out/'observations.csv.gz'), 'wb', compresslevel=5, mtime=0) as z, \
            io.TextIOWrapper(z, encoding='utf8', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow('scan seq a b m n timestamp t_s t_h phase Vp_mV In_mA R_ohm dev channel source_row'.split())
        for p, (i, v) in enumerate(ert(profile=profile)):
            scan, pos = divmod(p, Q)
            q, a, b, m, n, g = seq[pos][:6]
            ensure(i == p+2 and int(v[b'A']) == q, 'row order', i, q)
            if p < len(bg):
                ensure(bg[p] == tuple(v[k] for k in (b'A', b'K', b'L', b'V', b'Z')), 'duplicate background', i)
            ensure(v[b'Z'] == v[b'AA'] and v[b'M'] == b'500', 'column identity', i)
            ensure(abs(float(v[b'AD'])-g) < 1e-10, 'sequence lookup', i)
            t = round(float(v[b'Z']) * 86400) - epoch
            ensure(abs(float(v[b'AB'])*3600 - (t-4)) < .001, 'time anchor', i)
            if previous is not None:
                ensure(t >= previous, 'time reversal', i)
                if t-previous >= 120:
                    ensure(q == 1, 'large within-scan gap', i)
                    gaps.append((scan+1, timestamp(previous), timestamp(t), t-previous))
            previous = t
            u, current, dev, channel = float(v[b'K']), float(v[b'L']), float(v[b'H']), int(v[b'V'])
            ensure(1 <= channel <= 6, 'channel', i)
            if current:
                resistance = u/current
                ensure(math.isclose(resistance, float(v[b'AC']), rel_tol=1e-12, abs_tol=1e-12), 'Vp/In', i)
            else:
                ensure(v[b'AC'] == b'#DIV/0!', i, v[b'AC'])
                zero.append((i, scan+1, q, t))
                resistance = math.nan
            arrays['relative_s'][p] = t
            arrays['resistance_ohm'][p] = resistance
            arrays['voltage_mv'][p] = u
            arrays['current_ma'][p] = current
            arrays['dev'][p] = dev
            arrays['channel'][p] = channel
            w.writerow((scan+1, q, a, b, m, n, timestamp(t), t, t/3600, phase(t),
                        u, current, resistance if current else None, dev, channel, i))
    ensure(profile['instrument_rows'] == N*Q and len(zero) == 1, 'ERT coverage', profile, zero)
    ensure(len(gaps) == 38, 'clock jumps', len(gaps))
    arrays = {k: v.reshape(N, Q) for k, v in arrays.items()}
    np.savez_compressed(out/'observations.npz', **arrays)
    write_csv(out/'gaps.csv', 'next_scan previous_end next_start gap_s', gaps)
    times, R = arrays['relative_s'], arrays['resistance_ohm']
    summary = []
    for scan, t in enumerate(times):
        start, stop, mid = map(int, (t[0], t[-1], t[Q//2]))
        label = phase(start) if phase(start) == phase(stop) else 'cross_'+phase(stop)
        summary.append((scan+1, start, stop, mid, mid/3600, label, stop-start, timestamp(start),
                        timestamp(stop), int(np.isfinite(R[scan]).sum())))
    write_csv(out/'scans.csv', 'scan start_s end_s mid_s mid_h phase span_s start_time end_time finite_R', summary)
    audit['ert'] = dict(worksheet_profile=profile, background_worksheet_profile=bgprof,
        background_duplicate_prefix_rows=len(bg), background_duplicate_fields='A,K,L,V,Z',
        row_count=N*Q, scan_count=N, configurations_per_scan=Q, valid_resistance=int(np.isfinite(R).sum()),
        zero_current_excel_row_scan_seq_s=zero, scan_counts=Counter(r[5] for r in summary),
        row_counts=Counter(phase(int(t)) for t in times.ravel()),
        anchor_local=ANCHOR.isoformat(), workbook_AB_anchor_local=timestamp(4),
        workbook_AB_anchor_row=16415, start_time=summary[0][7], end_time=summary[-1][8],
        chronological=True, interscan_gaps_ge_120s=len(gaps), within_scan_gaps_ge_120s=0,
        scan_span_min_median_max_s=[float(x) for x in np.quantile(times[:, -1]-times[:, 0], [0,.5,1])],
        time_field_M_constant=500, drive_channels=sorted(int(c) for c in np.unique(arrays['channel'])))


def source_proxies(out, audit, stations, offline):
    """Read only selected numerical input rows from authors' model; no simulation."""
    import model_metadata as md
    md.OFFLINE = offline
    records = md.directory()
    data = {}
    for name in MODEL_SHA:
        raw = md.read(records[MODEL + name])
        ensure(hashlib.sha256(raw.encode('ascii')).hexdigest() == MODEL_SHA[name], 'model digest', name)
        data[name] = [s for s in raw.splitlines() if s.strip()]
    dis, wel, ssm = [data[name] for name in MODEL_SHA]
    ensure(list(map(int, dis[1].split())) == [9, 244, 429, 3, 2, 3], 'dimensions/units')
    X = [float(t) for r in dis[4:47] for t in r.split()]
    Y = [float(t) for r in dis[48:73] for t in r.split()]
    elev = [float(r[10:20]) for r in dis[73:83]]
    lengths = [float(r.split()[0]) for r in dis[83:]]
    # Dimensions are nominally 1 cm; 2 columns and 17 rows are locally adjusted.
    ensure(len(X) == 429 and len(Y) == 244 and min(X+Y)>0
           and abs(sum(X)-429)<1e-6 and abs(sum(Y)-244)<1e-6, 'grid')
    ensure(elev == list(range(36, -1, -4)) and lengths == [1440, 4320, 20160], 'periods', elev, lengths)

    def blocks(arr):
        j = 2
        for _ in range(3):
            n = int(arr[j].split()[0])
            yield [line.split() for line in arr[j+1:j+1+n]]
            j += 1+n
        ensure(j == len(arr), 'model input rows')

    wel_parts, ssm_parts = list(blocks(wel)), list(blocks(ssm))
    ensure([len(r) for r in wel_parts] == [522, 525, 522], 'WEL periods')
    ensure([len(r) for r in ssm_parts] == [438, 441, 438], 'SSM periods')
    active = {(p, *map(int, r[:3])): float(r[3]) for p, part in enumerate(wel_parts, 1)
              for r in part if float(r[3]) != 0}
    solute = {(p, *map(int, r[:3])): (float(r[3]), int(r[4])) for p, part in enumerate(ssm_parts, 1)
              for r in part if float(r[3]) != .319}
    ensure(set(active) == set(solute) == {(2, 2, i, 50) for i in (82, 123, 163)}, 'source indices')
    ensure(set(active.values()) == {5.} and set(solute.values()) == {(.6655, 2)}, 'source values')

    def grid_xy(row, col):
        return (round((sum(X[:col-1]) + X[col-1]/2)/100, 8),
                round((sum(Y[row:]) + Y[row-1]/2)/100, 8))

    # Zone geometry is asymmetric: test both orientations against all 44 interior wells.
    zero = Counter((int(r[1]), int(r[2])) for r in wel_parts[0] if float(r[3]) == 0)
    ensure(len(zero) == 58 and set(zero.values()) == {9}, 'observation locations')
    projected = [grid_xy(*k) for k in zero if 10 <= k[1] <= 420]
    interior = {name: xy for name, xy in stations.items() if name.startswith('W')}
    check = {}
    for flip in (False, True):
        matches = [min((math.dist(xy, (x, 2.44-y if flip else y)), name) for name, xy in interior.items())
                   for x, y in projected]
        ensure(len({n for d, n in matches}) == len(projected) == 44, 'station correspondence')
        dd = [d for d, n in matches]
        check['row1_at_low_y' if flip else 'row1_at_high_y'] = {
            'median_m': float(np.median(dd)), 'max_m': max(dd), 'within_1cm': int(sum(d <= .01 for d in dd))}
    ensure(check['row1_at_high_y']['median_m'] < check['row1_at_low_y']['median_m'], check)
    src = []
    for key, rate in sorted(active.items()):
        p, layer, row, col = key
        x, y = grid_xy(row, col)
        top, bottom = [(elev[0]-elev[i])/100 for i in (layer-1, layer)]
        src.append((len(src)+1, x, y, (top+bottom)/2, top, bottom, .08, rate, 0, lengths[p-1]/60,
                    p, layer, row, col, *solute[key], 'model_cell_proxy_not_survey'))
    write_csv(out/'sources.csv',
              'source x_m y_m model_depth_m layer_top_m layer_bottom_m water_table_approx_depth_m '
              'rate_ml_min start_h end_h model_period model_layer model_row model_col ssm_value ssm_type provenance', src)
    audit['source_model'] = dict(input_folder=MODEL, sha256_by_input=MODEL_SHA, period_minutes=lengths,
        model_grid_cm=[429, 244, 36], x_y_orientation_check=check, injection_cells=len(src),
        separate_experiment='Injection into porous media at water table (~0.08 m depth); not into wells.',
        caveat='The three XY coordinates and model-layer midpoint are cell proxies, not surveyed truth.')


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def build(offline, dest):
    verify()
    with TemporaryDirectory(dir=dest.parent) as tmp:
        out = Path(tmp)
        audit = dict(doi=DOI, paper_doi=PAPER, workbook_archive=DATA.name, workbook_sha256=SHA256,
                     licence='CC BY-NC 4.0; local research only, no raw or standardised tables in distribution')
        stations, seq, C = geometry(out, audit)
        fluid(out, audit, stations, C)
        source_proxies(out, audit, stations, offline)
        acquisition(out, audit, seq)
        audit['outputs'] = {p.name: {'sha256': digest(p), 'bytes': p.stat().st_size}
                            for p in sorted(out.iterdir()) if p.is_file()}
        (out/'audit.json').write_text(json.dumps(audit, ensure_ascii=False, indent=2)+'\n', encoding='utf8')
        dest.mkdir(parents=True, exist_ok=True)
        # Do not touch other analyses. Publish only after all pinned input checks succeeded.
        for name in [*audit['outputs'], 'audit.json']:
            os.replace(out/name, dest/name)
    print(json.dumps(audit['ert'], indent=2))
    print('Verified and exported:', dest.resolve(), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--offline', action='store_true', help='Read cached ranges only; never request remote data')
    parser.add_argument('--output', type=Path, default=RAW/'derived')
    args = parser.parse_args()
    build(args.offline, args.output)


