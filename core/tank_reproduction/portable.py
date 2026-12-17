"""Optional cross-platform recomputation; no original script or lock is edited."""
from pathlib import Path
import sys
from run import digest, numeric_check, read_csv, require

TANK = Path.cwd()
REF = Path(sys.argv[1])
sys.path.insert(0, str(TANK))
import instrument as inst

# Verify recorded protocol and source hashes. The original output byte hashes
# are reported separately; check the newly computed nominal aggregates first.
recorded = inst.lock(strict=False)
before = {k:digest(TANK / k) for k in recorded}
for k, v in before.items():
    if k.endswith('.py'):
        require(v == recorded[k], 'changed original code: ' + k)
    print('Original reference hash match:', k, v == recorded[k], flush=True)

for table, source in [('risk','comparison/decomposition'), ('controls','comparison/periods'),
                      ('held_lines','comparison/lines'), ('timeline','comparison/bins'),
                      ('spatial_ec','fluid/spatial_summary'), ('embedded_ec','fluid/embedded_channels')]:
    reference = [r for r in read_csv(REF / (table + '.csv')) if r['run'] in ('nominal','nominal_148')]
    rows = read_csv(TANK / (source + '.csv'))
    if table == 'held_lines':
        rows = [r for r in rows if r['setting'] in ('main','A_to_cross')]
    if table == 'timeline':
        rows = [r for r in rows if r['setting'] == 'main']
    rows = [{k:(reference[0][k] if k == 'run' else r[k]) for k in reference[0]} for r in rows]
    print('Nominal aggregate maximum absolute difference:', table, numeric_check(reference,rows), flush=True)

inst.BASE.mkdir(exist_ok=True)
reject = inst.acquire()
xyz, q, seq, line, barriers = inst.geometry()
ops = inst.cmp.operators(xyz,q,seq,line)
Y, same, fresh = inst.sensitivity_y(ops,seq,line,reject)
for mode, mask in zip(inst.ANALYSES,(same,fresh),strict=True):
    inst.sensitivity_fit(mode,mask,Y,ops,q,seq,line,barriers)
inst.fluid(reject)

require(inst.lock(strict=False) == recorded, 'changed amendment')
require({k:digest(TANK / k) for k in recorded} == before, 'nominal files changed during sensitivity')
inst.save(inst.BASE / 'audit.json',dict(protocol_sha256=inst.PIN, amendment_sha256=inst.AMD,
          mode='numerical', original_reference=recorded, local_originals=before,
          portable_sha256=digest(Path(__file__))))
print('Numerical sensitivity complete; independent readback and final comparison still required.')
