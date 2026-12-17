"""Read only precomputed fine *models*, not responses. No forward solve or fit."""
from pathlib import Path
import csv
import hashlib
import json
import os
import sys
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE.parent))
from forward import axes


def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    folder=ROOT/'decision/sources/fine'
    manifest=json.loads((HERE.parent/'results/inputs.json').read_text())
    features=ROOT/'sampling/depth/features.csv'
    assert digest(features)==json.loads((features.parent/'lock.json').read_text())['files'][features.name]
    with features.open(encoding='utf8') as f:
        ports=list(csv.DictReader(f))
    layer=np.array([int(r['layer']) for r in ports])
    zs=np.array([float(r['depth_m']) for r in ports])
    assert len(ports)==13 and np.array_equal((zs-6)//4,layer)
    nodes=axes('fine')
    x,y,z=[(a[:-1]+a[1:])/2 for a in nodes]
    ix=np.where((x>=5)&(x<9))[0]
    iy=np.where((y>=3)&(y<7))[0]
    iz=np.where((z>=6)&(z<30))[0]
    assert (len(ix),len(iy),len(iz))==(8,8,48)
    with (folder/'fields.csv').open(encoding='utf8') as f:
        states={r['state']:r['reference'] for r in csv.DictReader(f)}
    data={}
    for label in states:
        path=folder/(label+'.npz')
        assert digest(path)==manifest[path.relative_to(ROOT).as_posix()]
        with np.load(path) as d:
            field=d['model'].reshape(len(x),len(y),len(z))
            data[label]=field[np.ix_(ix,iy,iz)]
    groups={}
    summary={}
    rows=[]
    for name,base in states.items():
        if name=='hetero':
            continue
        delta=100*(data[name]-data[base])
        means=delta.reshape(8,8,6,8).mean(axis=(0,1,3))
        # Independent integration: the four 2 x 2 m horizontal blocks, then average.
        blocks=delta.reshape(2,4,2,4,6,8).mean(axis=(1,3,5))
        assert np.allclose(means,blocks.mean(axis=(0,1)),atol=1e-12,rtol=0.)
        grp='null' if name=='unit' else ('body' if name.startswith('body') else 'screen')
        if grp!='null':
            groups.setdefault(grp,[]).append(means/means[np.argmax(abs(means))])
        rows.append(dict(case=name,reference=base,family=grp,
                         **{'layer_'+str(i):v for i,v in enumerate(means)},
                         **{r['port']:v for r,v in zip(ports,means[layer],strict=True)}))
        print(name, np.round(means,8))
    for name,design in groups.items():
        a=np.asarray(design)
        summary[name]=dict(n=len(a),rank=int(np.linalg.matrix_rank(a,tol=1e-10)),
                           max_unit_scale_gap=float(np.abs(a-a[0]).max()),normalized_profile=a[0].tolist())
    print('MLS support:',summary)
    out=HERE/'legacy_profiles.csv'
    with out.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    report=dict(unit='100 times within-cell log conductivity difference, then volume mean',
                support='x [5,9), y [3,7), z [6,30) at 4 m resolution; 512 fine cells per layer',
                groups=summary,source_field_hashes_checked=len(states),features_sha256=digest(features),
                script=digest(Path(__file__)),table=digest(out))
    (HERE/'legacy.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n',encoding='utf8',newline='\n')


if __name__=='__main__':
    main()
