"""Freeze electrical choices, without opening water outcomes. Python 3.11+, standard library."""
from collections import Counter, defaultdict
import argparse, csv, hashlib, itertools, json
from datetime import date, timedelta
from fractions import Fraction as Q
from pathlib import Path
from statistics import mean

MODELS = ('K', 'Z', 'ZK', 'F', 'smooth')
ARMS = ('current', 'previous', 'first')

def require(ok, reason):
    if not ok:
        raise ValueError(reason)

def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, strict=True))

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def encode(obj):
    return (json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False) + '\n').encode()

def freeze(q1):
    hashes = {}
    def table(name):
        p = q1 / 'sampling' / name
        hashes[name] = digest(p)
        return read(p)
    ports = [r['channel'] for r in table('electrical/geometry.csv')]
    require(len(set(ports)) == len(ports) == 13, 'Port inventory')
    pairs = list(itertools.combinations(range(13), 2))
    laws, calendars = {}, []
    for source, models in [('electrical', ('K', 'F', 'smooth')), ('depth', ('Z', 'ZK'))]:
        prof = table(source + '/profiles.csv')
        daily = table(source + '/dates.csv')
        for model in models:
            groups = defaultdict(list)
            for r in prof:
                if r['model'] == model:
                    groups[r['date']].append(r)
            ids = [(d, r['survey']) for d, g in groups.items() for r in g]
            require(len(groups) == 15 and len(ids) == len({s for _, s in ids}) == 30, 'Survey count')
            calendars.append(sorted(ids))
            selected = [r for r in daily if r['model'] == model]
            require(len(selected) == 15 and {r['date'] for r in selected} == set(groups), 'Date coverage')
            for r in selected:
                g = groups[r['date']]
                require(len(g) == int(r['n_surveys']), 'Repeat count')
                values = [mean(Q(t[c]) for t in g) for c in ports]
                require(all(abs(x - Q(r[c])) < Q(1, 10**10) for c, x in zip(ports, values)), 'Signed means')
                z = [round(x * 10**8) for x in values]
                require(z == [round(Q(r[c]) * 10**8) for c in ports], 'Eight-decimal scores')
                # All maximizers of the pair sum form the uniform two-port law.
                sums = [z[a] + z[b] for a, b in pairs]
                best = max(sums)
                laws[model, r['date']] = [list(p) for p, v in zip(pairs, sums) if v == best]
    require(all(x == calendars[0] for x in calendars), 'Unequal survey rosters')
    days = sorted({d for d, _ in calendars[0]})
    dates = [date.fromisoformat(d) for d in days]
    gaps = Counter((d - p).days for p, d in zip(dates, dates[1:]))
    require(days[0] == '2002-07-16' and gaps == {1: 10, 2: 4}, 'Previous-date gaps')
    assignments = []
    for i, d in enumerate(days[1:], 1):
        for m in MODELS:
            for arm, source in zip(ARMS, (d, days[i-1], days[0])):
                assignments.append([d, (dates[i]+timedelta(days=1)).isoformat(), m, arm, source, laws[m, source]])
    require(len(assignments) == 210, 'Assignment count')
    return dict(script_sha256=digest(Path(__file__)), input_sha256=hashes, ports=ports, assignments=assignments)

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--q1', type=Path, required=True)
    p.add_argument('--seal', type=Path, required=True)
    a = p.parse_args()
    data = encode(freeze(a.q1))
    with a.seal.open('xb') as f:
        f.write(data)
    require(a.seal.read_bytes() == data, 'Seal write')
    print('PASS 210 assignments; private seal SHA-256:', digest(a.seal))
