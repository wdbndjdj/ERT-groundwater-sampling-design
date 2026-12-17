"""Unit-conductivity DC transfer in a finite tank with optional vertical holes.

The tensor product is horizontal (perforated rectangular mesh) x vertical.
Pores are not resolved. Lumped nodal finite volumes, balanced currents and no
normal flux at the outside or at an excised cell. No half-space correction.
Only the cached geometry is read. ABMN are zero-based internally.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

for env in ('MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'BLIS_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[env] = '1'
sys.dont_write_bytecode = True
import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
DATA = HERE/'derived'
PHYS = HERE.parents[1]/'physics'
OUT = HERE/'physics'
PIN = '7d7dfc23e28ac6dd8a2016b2477e6d9e9db4f9b5417c50d92877580ed2022de0'
DIMS = (4.2926, 2.4384, .36)
PARAM = (20, 12, 4)
EDGES = tuple(np.linspace(0., d, n+1) for d, n in zip(DIMS, PARAM))


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def verify(*names):
    check(sha(HERE/'PROTOCOL.md') == (HERE/'PROTOCOL.sha256').read_text().split()[0] == PIN, 'protocol changed')
    audit = json.loads((DATA/'audit.json').read_text(encoding='utf8'))
    for name in names:
        check(sha(DATA/name) == audit['outputs'][name]['sha256'], 'input changed: '+name)
    return audit


def table(name):
    with (DATA/name).open(newline='', encoding='utf8') as f:
        return list(csv.DictReader(f))


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False, default=lambda x:x.tolist())+'\n', encoding='utf8')
    json.loads(path.read_text(encoding='utf8'))


def putcsv(path, rows):
    check(len(rows) > 0, 'empty '+str(path))
    with path.open('w', newline='', encoding='utf8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    with path.open('r', newline='', encoding='utf8') as f:
        check(sum(1 for _ in csv.DictReader(f)) == len(rows), 'CSV count '+str(path))


def geometry():
    verify('electrodes.csv', 'sequence.csv', 'barriers.csv')
    electrodes = [r for r in table('electrodes.csv') if r['kind']=='surface']
    measurements = [r for r in table('sequence.csv') if r['kind']=='surface']
    barriers = np.array([[float(r[k]) for k in ('xmin_m','xmax_m','ymin_m','ymax_m')] for r in table('barriers.csv')])
    ids = [int(r['electrode']) for r in electrodes]
    xyz = np.array([[float(r[k]) for k in ('x_m','y_m','depth_m')] for r in electrodes])
    q = np.array([[ids.index(int(r[k])) for k in 'abmn'] for r in measurements], int)
    seq = np.array([int(r['seq']) for r in measurements], int)
    line = np.array(['ABCD'.index(r['line']) for r in measurements], int)
    check(np.array_equal(np.bincount(line), [84,21,21,27]) and len(ids)==44 and np.all(xyz[:,2]==0.), 'array')
    check(np.all(np.diff(seq)>0) and np.array_equal(np.unique(q), np.arange(len(ids))), 'ordering')
    for j in range(4):
        check(not np.intersect1d(q[line==j],q[line!=j]).size, 'electrode sharing')
    return xyz,q,seq,line,barriers


def grid(xyz, barriers, h, nz, dims=DIMS, blocks=PARAM):
    """The same nodes are used with and without excision."""
    check(nz % blocks[2] == 0, 'block alignment')
    axes=[]
    for axis in (0,1):
        pts = np.r_[np.linspace(0., dims[axis], blocks[axis]+1),
                    barriers[:, 2*axis:2*axis+2].ravel(), xyz[:,axis]]
        pins = np.unique(np.round(pts,12))
        segments = [np.linspace(x, y, math.ceil((y-x)/h)+1)[:-1] for x,y in zip(pins,pins[1:])]
        a = np.concatenate([*segments, [pins[-1]]])
        check(a[0]==0 and a[-1]==dims[axis] and max(np.diff(a))<=h+1e-11 and min(np.diff(a))>1e-6, 'nodes')
        axes.append(a)
    return (*axes, np.linspace(0., dims[2], nz+1))


def perforation(x,y,holes):
    mx = (x[1:]+x[:-1])*.5
    my = (y[1:]+y[:-1])*.5
    good = np.ones((len(mx),len(my)), bool)
    for xl,xr,yl,yr in holes:
        inside = ((mx>=xl)&(mx<=xr))[:,None] & ((my>=yl)&(my<=yr))[None,:]
        good[inside] = False
    target = x[-1]*y[-1] - sum((xr-xl)*(yr-yl) for xl,xr,yl,yr in holes)
    check(abs((np.diff(x)[:,None] * np.diff(y)[None,:])[good].sum() - target)<1e-10, 'hole area')
    return good


def response(Z,q):
    a,b,m,n=q.T
    return (Z[m,a]-Z[m,b]) - (Z[n,a]-Z[n,b])


def plane(nodes, xyz, mask):
    x,y,_ = nodes
    i,j = np.where(mask)
    u = np.arange(len(x)*len(y)).reshape(len(x),len(y))
    full = np.column_stack([u[i,j],u[i+1,j],u[i,j+1],u[i+1,j+1]])
    # Discard only degrees entirely inside holes. Hole boundary nodes remain.
    live, corners = np.unique(full.ravel(), return_inverse=True)
    corners = corners.reshape(-1,4)
    n = len(live)
    loc = np.full(u.size,-1,dtype=int)
    loc[live] = np.arange(n)
    ix,iy = [np.abs(axis[:,None]-pos[None,:]).argmin(0) for axis,pos in zip((x,y), xyz.T[:2])]
    site = loc[u[ix,iy]]
    check(np.allclose(np.c_[x[ix],y[iy]],xyz[:,:2],atol=1e-11,rtol=0) and min(site)>=0, 'electrode on inactive node')
    dx,dy = np.diff(x)[i],np.diff(y)[j]
    mass = np.bincount(corners.ravel(),np.repeat(dx*dy/4,4),minlength=n)
    p = corners[:,[0,2,0,1]].ravel()
    q = corners[:,[1,3,2,3]].ravel()
    wx,wy = dy/(2*dx),dx/(2*dy)
    w = np.column_stack([wx,wx,wy,wy]).ravel()
    K = sparse.coo_matrix((np.r_[w,w,-w,-w], (np.r_[p,q,p,q],np.r_[p,q,q,p])),shape=(n,n)).tocsc()
    check(np.max(abs(K@np.ones(n)))<1e-9, 'horizontal conservation')
    Q = np.zeros((n,len(site)-1))
    Q[site[:-1], np.arange(len(site)-1)] = 1.
    Q[site[-1],:] = -1.
    return K, mass, Q, site, corners, dx, dy, i, j


def modes(K, mass, Q, z):
    dz = np.diff(z)
    mz = (np.r_[0.,dz]+np.r_[dz,0.])/2
    L = np.diff(np.eye(len(z)),axis=0)
    kz = L.T @ ((1/dz)[:,None]*L)
    eig,V = linalg.eigh(kz,np.diag(mz))
    check(abs(eig[0])<1e-7 and min(eig[1:])>0, 'vertical spectrum')
    n, nr = Q.shape
    fields = np.zeros((n,len(z),nr+1))
    for k,lam in enumerate(eig):
        # Q is applied at z=0, so the transformed RHS is V[0,k] * Q.
        # The singular zero mode alone needs one horizontal gauge.
        c = n if k else n-1
        A = K + sparse.diags(lam*mass,format='csc') if k else K[:-1,:-1]
        solver = splu(A.tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,
                      options={'SymmetricMode':True})
        fields[:c,k,:nr] = solver.solve(Q[:c]*V[0,k])
        del solver
    # Chunked in-place basis conversion. Final electrode is the reference.
    for start in range(0,n,1024):
        batch = fields[start:start+1024]
        batch[:] = V@batch
    worst = 0.
    for k in range(len(z)):
        u=fields[:,k,:nr]
        hu=(K@u)*mz[k]
        if k: hu += (mass/dz[k-1])[:,None]*(u-fields[:,k-1,:nr])
        if k<len(dz): hu += (mass/dz[k])[:,None]*(u-fields[:,k+1,:nr])
        if k==0: hu-=Q
        worst = max(worst, float(abs(hu).max()))
    imbalance = float(np.max(abs(Q.sum(0))))
    check(imbalance<1e-12 and worst<1e-7, ('current balance',imbalance,worst))
    return fields,dict(max_current_imbalance_A=imbalance, max_system_residual_A=worst)


def block_sums(fields, corners, dx, dy, i, j, nodes, blocks, abmn):
    """dR/dlog(sigma) = -sum over active cell edges of g_e dU_AB dU_MN.

    Group rows by parameter block; use electrode Gram products in place of
    materialising a survey-by-cell Jacobian. Includes all 12 edges per cell.
    """
    x,y,z = nodes
    ne = fields.shape[-1]
    nc = np.prod(blocks)
    bx,by,bz = blocks
    cx = np.floor((x[i]+x[i+1])*(.5*bx/x[-1])).astype(int)
    cy = np.floor((y[j]+y[j+1])*(.5*by/y[-1])).astype(int)
    J = np.zeros((len(abmn),nc))
    dz=np.diff(z)
    perz=len(dz)//bz
    for h in np.unique(cx*by+cy):
        s = np.flatnonzero((cx*by+cy)==h)
        vx = corners[s]
        xx,yy=dx[s],dy[s]
        for k in range(bz):
            l,r=k*perz,(k+1)*perz
            val = fields[vx,l:r+1,:]
            zz=dz[l:r]
            # Horizontal edges at a shared depth contribute via half-layer lumping.
            vz=np.r_[0.,zz]+np.r_[zz,0.]
            gx = ((yy/xx)[:,None]*vz[None,:])*.25
            gy = ((xx/yy)[:,None]*vz[None,:])*.25
            gz = ((xx*yy)[:,None]/zz[None,:])*.25
            ex = ((val[:,[0,2]]-val[:,[1,3]])*np.sqrt(gx)[:,None,:,None]).reshape(-1,ne)
            ey = ((val[:,[0,1]]-val[:,[2,3]])*np.sqrt(gy)[:,None,:,None]).reshape(-1,ne)
            ez = (np.diff(val,axis=2)*np.sqrt(gz)[:,None,:,None]).reshape(-1,ne)
            gram = ex.T@ex + ey.T@ey + ez.T@ez
            J[:,h*bz+k] = -response(gram,abmn)
    return J


def solve(nodes, xyz, q, holes, blocks=PARAM):
    t0 = time.perf_counter()
    mask = perforation(*nodes[:2],holes)
    K,mass,Q,site,corners,dx,dy,i,j = plane(nodes,xyz,mask)
    fields, diag = modes(K,mass,Q,nodes[2])
    Z = fields[site,0,:]
    R = response(Z,q)
    reciprocity = float(abs(R-response(Z,q[:,[2,3,0,1]])).max()/abs(R).max())
    check(reciprocity<1e-7,'reciprocity')
    J = block_sums(fields,corners,dx,dy,i,j,nodes,blocks,q)
    diag.update(grid_cells=[len(a)-1 for a in nodes], active_cells=int(len(i)*(len(nodes[2])-1)),
                active_nodes=int(K.shape[0]*len(nodes[2])), reciprocity=reciprocity,
                active_volume_m3=float(mass.sum()*nodes[2][-1]), seconds=time.perf_counter()-t0)
    return R,J,diag


def direct_check():
    """Independent full 3-D assembly on the coarser grid and an external tensor solver check."""
    sys.path.insert(0,str(PHYS))
    from spectral import Uniform
    from dc3d import _operators
    xyz,q,seq,line,barriers = geometry()
    sample = [k for i in range(4) for k in np.where(line==i)[0][[0,-1]]]
    ids,inv = np.unique(q[sample].ravel(),return_inverse=True)
    q = inv.reshape(-1,4)
    xyz=xyz[ids]
    blocks=(4,3,2)
    nodes = grid(xyz,barriers,.45,4,blocks=blocks)
    shape = tuple(len(a) for a in nodes)
    x,y,z = nodes
    ix,iy=[np.abs(a[:,None]-v).argmin(axis=0) for a,v in zip(nodes[:2],xyz.T[:2])]
    site=np.ravel_multi_index((ix,iy,np.zeros(len(ix),int)),shape)
    b=np.zeros((int(np.prod(shape)),len(ix)-1))
    b[site[:-1],np.arange(len(ix)-1)]=1
    b[site[-1],:] = -1
    widths = np.diff(x)[:,None,None]*np.diff(y)[None,:,None]*np.diff(z)[None,None,:]
    D,G = _operators(nodes,widths)
    block_ids = tuple(np.floor((a[1:]+a[:-1])*(.5*nb/a[-1])).astype(int) for a,nb in zip(nodes,blocks))
    param = np.ravel_multi_index(np.meshgrid(*block_ids,indexing='ij'),blocks).ravel()
    basis = sparse.csr_matrix((np.ones(len(param)),(np.arange(len(param)),param)),shape=(len(param),np.prod(blocks)))
    rng=np.random.default_rng(20261216)
    v=rng.normal(size=np.prod(blocks)); eps=1e-4
    metrics = {}
    def rel(a,b):
        return float(np.linalg.norm(a-b)/np.linalg.norm(b))
    for mode, holes in [('solid',barriers),('plain',[])]:
        R,J,diag=solve(nodes,xyz,q,holes,blocks)
        active=np.repeat(perforation(x,y,holes).ravel(),len(z)-1)
        def full(t):
            s=active.astype(float)*np.exp(t*v[param])
            g=G@s
            A=(D.T@D.multiply(g[:,None])).tocsc()
            # Use a different gauge from the vertical-mode solver.
            live=np.flatnonzero(A.diagonal()>0)[1:]
            lu=splu(A[live,:][:,live],permc_spec='COLAMD')
            f=np.zeros((len(b),len(site)))
            f[live,:-1]=lu.solve(b[live])
            return response(f[site],q)
        rref=full(0.)
        fd=(full(eps)-full(-eps))/(2*eps)
        diag.update(direct_transfer_relative_l2=rel(R,rref), fd_direction_relative_l2=rel(J@v,fd))
        check(diag['direct_transfer_relative_l2']<1e-6 and diag['fd_direction_relative_l2']<1e-4, diag)
        if not len(holes):
            b0 = Uniform(nodes,xyz,q)
            rb,jb = b0.forward(np.zeros(b0.ncell),jac=True,basis=basis,corrected=False)
            diag.update(tensor_transfer_relative_l2=rel(R,rb),tensor_jacobian_relative_l2=rel(J,jb))
            check(max(diag['tensor_transfer_relative_l2'],diag['tensor_jacobian_relative_l2'])<1e-6,diag)
        metrics[mode]=diag
    return metrics


def screen(R,J,Rf,Jf):
    def one(r,j):
        full = np.sum(abs(j),axis=1)
        c = np.divide(abs(r),full,out=np.zeros_like(r),where=full>0)
        a = abs(r)/np.median(abs(r))
        good = np.isfinite(r)&np.isfinite(j).all(1)&(a>=.001)&(c>=.01)
        return good,a,c
    good,a,c=one(R,J)
    fine,af,cf=one(Rf,Jf)
    with np.errstate(divide='ignore',invalid='ignore'):
        rel=abs(R/Rf-1)
    use=good & fine & (R*Rf>0.) & (rel<=.25)
    row_error = [float(abs(j[use].sum(1)/r[use]+1.).max()) for r,j in [(R,J),(Rf,Jf)]]
    check(max(row_error)<2e-7,'homogeneity')
    check(np.all(np.isfinite(rel[use])),'finite screening')
    return use, dict(amplitude=a,amplitude_fine=af,cancellation=c,cancellation_fine=cf,
                     transfer_relative_error=rel),row_error


def main(check_only=False):
    xyz,q,seq,line,barriers=geometry()
    OUT.mkdir(parents=True,exist_ok=True)
    tests=direct_check()
    save(OUT/'direct_check.json',tests)
    print(json.dumps(tests,indent=2),flush=True)
    if check_only: return
    meta={'protocol':PIN,'source_sha256':sha(__file__),'small_mesh':tests,'dimensions_m':DIMS,'block_counts':PARAM}
    geometries=[]
    for mode, holes in [('solid',barriers),('plain',[])]:
        sub={}
        fields=[]
        for resolution,spacing,nz in [('primary',.04,12),('refined',.025,20)]:
            nodes=grid(xyz,barriers,spacing,nz)
            R,J,diag=solve(nodes,xyz,q,holes)
            sub[resolution]=diag
            fields.extend([R,J])
            print(mode,resolution,diag,flush=True)
        R,J,Rf,Jf=fields
        use,quality,errors=screen(R,J,Rf,Jf)
        sub['homogeneity_max_abs']=errors
        sub['support_by_line']=np.bincount(line[use],minlength=4)
        sub['transfer_refinement_error_median_p90_max']=np.quantile(quality['transfer_relative_error'],[.5,.9,1.])
        sub['sensitivity_relative_l2_primary_to_refined']=float(np.linalg.norm(J[use]/R[use,None]-Jf[use]/Rf[use,None])/np.linalg.norm(Jf[use]/Rf[use,None]))
        geom = [{'seq':int(seq[i]),'line':'ABCD'[line[i]],'R_unit':r,'R_fine':Rf[i],
                 **{k:v[i] for k,v in quality.items()},'eligible':int(use[i])} for i,r in enumerate(R)]
        putcsv(OUT/(mode+'_geometry.csv'),geom)
        path=OUT/(mode+'.npz')
        np.savez_compressed(path,R=R,J=J,Rf=Rf,Jf=Jf,seq=seq,line=line,q=q,eligible=use)
        with np.load(path,allow_pickle=False) as saved:
            check(np.array_equal(R,saved['R']) and np.array_equal(Jf,saved['Jf']), 'operator cache')
        sub['npz_sha256']=sha(path)
        meta[mode]=sub
        geometries.append((R,use))
        print('accepted',mode,sub['support_by_line'],errors,flush=True)
    (r0,g0),(r1,g1)=geometries
    meta['joined_geometry_by_line']=np.bincount(line[g0&g1&(r0*r1>0)],minlength=4)
    save(OUT/'audit.json',meta)
    print('Geometry-only checks passed; common by line',meta['joined_geometry_by_line'],flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--check-only',action='store_true')
    main(ap.parse_args().check_only)

