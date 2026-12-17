"""Sample the physical coefficients on specified observation coordinates only.

This module never reads chemical labels, electrical outcomes, or holdout performance.
"""
from __future__ import annotations

import csv
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator

SITES = tuple(f"MP{i}" for i in range(1,16))
DEPTHS = (0.91,1.22,1.52,1.83,2.13,2.44,2.74,3.05)
METHODS = ("trilinear","block")
BLOCKS = tuple(f"b{i:03d}" for i in range(257))


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def read_csv(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def linear(a,b,f):
    return a + f*(b-a)


class Sampler:
    """One fixed sampling operator for all 15 stations, eight depth levels and contrasts."""
    def __init__(self,source:Path,sites:Path):
        cfg = json.loads((source/"configs/study.json").read_bytes())
        self.edges = tuple(np.asarray(cfg["block_"+d],float) for d in "xyz")
        self.axes = tuple(0.5*(v[:-1]+v[1:]) for v in self.edges)
        self.shape = tuple(len(v) for v in self.axes)
        require(self.shape==(8,8,4), "Block dimensions")
        basis = read_csv(source/"identifiability/basis.csv")
        require([r["region"] for r in basis]==["inner"]*256+["exterior"],"Exterior ordering")
        require([int(r["block0"]) for r in basis]==list(range(257)),"Block ordering")
        centres = np.array([[float(r[d+"_m"]) for d in "xyz"] for r in basis[:-1]])
        require(np.allclose(centres,list(product(*self.axes)),rtol=0,atol=1e-12),"Centres differ")
        require(self.axes[2][-1]==2.925,"Last centre changed")
        xy = {r["mp_id"]:(float(r["x_m"]),float(r["y_m"])) for r in read_csv(sites) if r["mp_id"] in SITES}
        self.keys = list(product(SITES,DEPTHS))
        self.points = np.array([(*xy[s],d) for s,d in self.keys])
        self.clipped = self.points.copy()
        self.clipped[:,2] = np.minimum(self.points[:,2], self.axes[2][-1])
        self.stencils = []
        for (s,d),p,z in zip(self.keys,self.points,self.clipped,strict=True):
            require(all(a[0]<=v<=a[-1] for a,v in zip(self.axes,z)), "No horizontal extrapolation")
            low = tuple(min(len(a)-2,np.searchsorted(a,v,"right")-1) for a,v in zip(self.axes,z))
            frac = tuple((v-a[i])/(a[i+1]-a[i]) for i,a,v in zip(low,self.axes,z))
            cell = tuple(np.searchsorted(e,v,"right")-1 for e,v in zip(self.edges,p))
            iblock = int(np.ravel_multi_index(cell,self.shape))
            require(all(0<=t<=1 for t in frac) and 0<=iblock<=255,"Sampling domain")
            self.stencils.append((low,frac,iblock))
        require((self.points[:,2]!=self.clipped[:,2]).sum()==15,"Clipped station count")
        test = np.r_[np.ones(256),1000.]
        require(np.array_equal(self.project(test)[0]["trilinear"],np.ones(120)), "Constant preservation")
        # An affine field must be reproduced exactly up to ordinary rounding,
        # including the final clipped depth. Exterior values cannot affect this check.
        trend = np.array([1.,-2.,0.75])
        test[:256] = 3.+centres@trend
        got,_ = self.project(test)
        require(np.allclose(got["trilinear"],3.+self.clipped@trend,rtol=0,atol=1e-12),"Affine test")
        require(np.allclose(got["block"],3.+centres[[v[2] for v in self.stencils]]@trend,
                            rtol=0,atol=1e-12),"Block test")

    def details(self):
        records = []
        for (s,d),p,z,(lo,f,b) in zip(self.keys,self.points,self.clipped,self.stencils,strict=True):
            records.append(dict(mp_id=s,depth_m=d,x_m=p[0],y_m=p[1],trilinear_depth_m=z[2],
                                clipped=int(p[2]!=z[2]),low_i=lo[0],low_j=lo[1],low_k=lo[2],
                                x_fraction=f[0],y_fraction=f[1],z_fraction=f[2],constant_block0=b))
        return records

    def project(self,vec):
        require(vec.shape==(257,) and np.isfinite(vec).all(),"Expected 257 finite physical coefficients")
        model = vec[:-1].reshape(self.shape)
        tri,block = [],[]
        for (i,j,k),(fx,fy,fz),iblock in self.stencils:
            square = linear(model[i:i+2,j:j+2,k],model[i:i+2,j:j+2,k+1],fz)
            segment = linear(square[:,0],square[:,1],fy)
            tri.append(linear(segment[0],segment[1],fx))
            block.append(vec[iblock])
        out = {"trilinear":np.asarray(tri),"block":np.asarray(block)}
        independent = RegularGridInterpolator(self.axes,model,method="linear",bounds_error=True)(self.clipped)
        error = float(np.max(np.abs(independent-out["trilinear"])))
        require(error<1e-10,"Independent interpolation mismatch")
        return out,error

    def grid(self,vals):
        require(vals.shape==(120,) and np.isfinite(vals).all(),"Sample grid")
        return [dict(mp_id=s,depth_m=f"{d:.2f}",score=float(v))
                for (s,d),v in zip(self.keys,vals,strict=True)]
