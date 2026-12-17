"""Independent checks on the private daily timing outputs."""
import csv
import json
import sys
from datetime import date, timedelta
from fractions import Fraction as F
from pathlib import Path
from statistics import mean

root = Path(sys.argv[1])

def rows(n):
    with (root/(n+'.csv')).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))

if root.name=='chronology2':
    decisions = rows('decisions')
    delay = rows('delay')
    assert len(decisions)==345 and len(rows('outages'))==45 and len(delay)==23
    for r in decisions:
        assert date.fromisoformat(r['decision'])+timedelta(days=1)==date.fromisoformat(r['target'])
        if r['latest']:
            assert r['latest'] < r['cutoff_exclusive'] and r['latest'][:10] < r['target']
    for rule in delay:
        panel=[r for r in decisions if r['policy']==rule['policy']]
        assert len(panel)==len({r['target'] for r in panel})==15
        assert mean(F(r['shortfall_exact']) for r in panel)==F(rule['mean_shortfall_exact'])
    report=json.loads((root/'audit.json').read_bytes())
    assert report['labels_with_later_water']==report['labelled_headers']==14
    assert report['common_rewards']['both_up_to_two']=='43/897'
    assert report['common_rewards']['frozen_up_to_two']=='5/52'
    print('PASS 345 chronological decisions and 23 daily means')
else:
    panel=rows('daily')
    assert len(panel)==len({r['target'] for r in panel})==15
    gaps=[F(r['lag24'])-F(r['lag0']) for r in panel]
    assert sum(gaps)==1587 and sum(sorted(gaps)[-3:])==F(2779,2)
    worst=max(range(len(gaps)),key=lambda i:abs(gaps[i]))
    for policy in rows('summary'):
        daily = [F(r[policy['policy']]) for r in panel]
        for first,drop,field in [(0,False,'all15'),(1,False,'after_first'),(0,True,'omit_largest_lag24_gap'),(1,True,'after_first_and_omit_gap')]:
            assert mean(daily[i] for i in range(first,15) if not drop or i!=worst)==F(policy[field+'_exact'])
    audit=json.loads((root/'audit.json').read_bytes())
    assert audit['strict_and_close_timestamp_checks']==audit['selected_only_mutation_test']=='PASS'
    assert len(rows('trace'))==30 and len(rows('contrasts'))==105
    print('PASS 15 policy means across four common subsets and timing checks')
