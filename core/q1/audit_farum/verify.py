"""Verify the delivered audit and inspect the independently reproduced result."""
from __future__ import annotations
import csv
import hashlib
import json
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(flag, reason):
    if not flag:
        raise ValueError(reason)


def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))


def examine():
    old = json.loads((BASE/'matching/initial_run.json').read_text(encoding='utf-8'))
    tracked = [k for k in old['initial_sha256'] if k.endswith(('.npz','.csv'))]
    same = [k for k in tracked if sha(BASE/k)==old['initial_sha256'][k]]
    print('Initial vs final result hashes:',len(same),'of',len(tracked))
    metrics = rows(BASE/'matching/all_differences.csv')
    check(all(float(r['max_abs'])<=float(r['atol']) for r in metrics),'Reconciliation discrepancy')
    indexed = {r['check']:r for r in metrics}
    for item,n in [('nested_complete_ranks',972),('nested_pooled_losses',972),
                   ('nested_selected_index',12),('pair_mdae',1302),('pair_wins',226)]:
        check(int(indexed[item]['values'])==n, item+' count')
        print(item,n,indexed[item]['max_abs'])
    for part in ('tables','nested'):
        report = json.loads((BASE/part/'audit.json').read_text(encoding='utf-8'))
        check(report['max_certified_rel_gradient']<1e-9,part+' stationarity')
        print(part,'largest scaled gradient',report['max_certified_rel_gradient'])
    main = rows(BASE/'compact/Table_Farum.csv')
    checks = rows(BASE/'compact/Table_Farum_checks.csv')
    pairs = rows(BASE/'compact/Table_Farum_pairs.csv')
    check(len(main)==6 and len(checks)==29 and len(pairs)==12,'Compact table dimensions')
    for row in main:
        if row['metric']!='mdae':
            continue
        group = [p for p in pairs if p['event']==row['event']]
        check(len(group)==6 and sum(int(p['n_scored']) for p in group)==943,'Scored support')
        for key in ('B','K','H','S','F','M'):
            check(abs(float(row[key])-sum(float(p[key]) for p in group)/len(group))<1e-10,
                  f'Pair mean {key}')
        print(row['event'],'B−K',row['B_minus_K'],'H−K',row['H_minus_K'],'F−K',row['F_minus_K'])


if __name__=='__main__':
    if sys.argv[1:]==['--bundle']:
        manifest = (BASE/'SHA256SUMS').read_text(encoding='utf-8').splitlines()
        for line in manifest:
            digest,name = line.split('  ',1)
            path = (BASE/name).resolve()
            check(path.is_relative_to(BASE) and path.is_file(),name)
            check(sha(path)==digest,name+' checksum')
        print('Bundled files verified:',len(manifest))
    elif len(sys.argv)>1:
        raise SystemExit('Usage: python -B verify.py [--bundle]')
    examine()
