"""Exact combinatorial counts (integer CPU) and independent FP64 OpenCL replay."""
from __future__ import annotations
from bisect import bisect_right
from fractions import Fraction
from itertools import combinations
import math
import os
from pathlib import Path
import time
import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 1.e-10
BOUND = 4*TOL
WIDTH = 64
MAX_TILE = 1024


def ensure(condition, *detail):
    if not condition:
        raise ValueError(detail)


def guard(x):
    # For four binary64 numbers, gamma_3 * sum |x_i| is below this
    # envelope for every association, including reordering by the sampler.
    return math.ldexp(max(BOUND,max(map(abs,x))),-46)


def lift(x):
    """All inputs and both boundaries as exact powers-of-two-scaled integers."""
    z = list(map(float,x))
    ensure(4 <= len(z) <= 185 and all(math.isfinite(v) for v in z), 'invalid probe losses')
    ratios = [v.as_integer_ratio() for v in [*z,BOUND,guard(z)]]
    m = max(den for num,den in ratios)
    values = [num*(m//den) for num,den in ratios]
    return values[:-2],values[-2],values[-1]


def cpu_counts(x, certify=True):
    """Counts ordered within output as I, midpoint, P. No subset simulation."""
    values,bound,margin = lift(x)
    n = len(values)
    total = math.comb(n,4)
    a = sorted(values)
    pairs = sorted(u+v for u,v in combinations(a,2))
    # Lists retain repeated VALUES: each observation is a distinct index.
    # For each vertex, form the sums on all edges incident to that vertex.
    incident = [[v+w for j,w in enumerate(a) if j!=i] for i,v in enumerate(a)]

    def cdf(limit):
        # Ordered pairs of unordered edges on a complete graph. Remove
        # collisions at one vertex and restore identical edges once.
        all_pairs = sum(bisect_right(pairs,limit-t) for t in pairs)
        collisions = sum(sum(bisect_right(u,limit-t) for t in u) for u in incident)
        repeated = bisect_right(pairs,limit//2)
        count,remainder = divmod(all_pairs-collisions+repeated,6)
        ensure(remainder==0 and 0<=count<=total,'edge-count invariant',limit)
        return count

    if certify:
        # No subset ever crosses a decision boundary due to FP64 summation
        # order if these inclusive bands contain no exact four-sum.
        p = cdf(-bound-margin-1)
        at_negative = cdf(-bound+margin)-p
        below_positive = cdf(bound-margin-1)
        at_positive = cdf(bound+margin)-below_positive
        if at_negative or at_positive:
            p = cdf(-bound-1)
            i = total-cdf(bound)
        else:
            i = total-below_positive
        near = at_negative+at_positive
    else:
        p = cdf(-bound-1)
        i = total-cdf(bound)
        near = None
    return (i,total-i-p,p),near


def brute(x):
    """Tiny-input oracle: direct unordered combinations and exact fractions."""
    y = list(map(lambda z:Fraction.from_float(float(z)),x))
    count = [0,0,0]
    tol = Fraction.from_float(TOL)
    for group in combinations(y,4):
        z = sum(group)/4
        count[0 if z>tol else 2 if z< -tol else 1] += 1
    return tuple(count)


class GPU:
    """Optional, explicitly throttled checker. CPU counts remain authoritative."""
    def __init__(self):
        os.environ['PYOPENCL_NO_CACHE']='1'
        import pyopencl as cl
        devices = [d for p in cl.get_platforms() for d in p.get_devices()
                   if d.type & cl.device_type.GPU and d.double_fp_config
                   and d.double_fp_config & cl.device_fp_config.ROUND_TO_NEAREST
                   and 'cl_khr_fp64' in d.extensions.split() and d.max_work_group_size>=WIDTH]
        if not devices:
            raise RuntimeError('no suitable FP64 OpenCL GPU')
        d = next((d for d in devices if 'AMD' in d.platform.name),devices[0])
        self.meta = dict(platform=d.platform.name,device=d.name,driver=d.driver_version,
                         pyopencl=cl.VERSION_TEXT,fp64_flags=int(d.double_fp_config),
                         work_group=WIDTH,max_left_pairs_per_tile=MAX_TILE)
        self.cl = cl
        self.context = cl.Context(devices=[d])
        self.queue = cl.CommandQueue(self.context,properties=cl.command_queue_properties.PROFILING_ENABLE)
        src = (HERE/'enumerate4.cl').read_text(encoding='utf8')
        self.program = cl.Program(self.context,src).build(options=['-cl-std=CL1.2'])
        self.kernel = cl.Kernel(self.program,'count4')
        self.times = []
        self.tile = MAX_TILE
        self.pairs = {}

    def counts(self,x):
        cl=self.cl
        mf=cl.mem_flags
        v=np.ascontiguousarray(x,dtype=np.float64)
        n=len(v)
        ensure(v.shape==(n,) and 4<=n<=185 and np.isfinite(v).all(),'GPU probe array')
        if n not in self.pairs:
            # If j>n-3, no two distinct indices can follow this pair.
            ab=np.stack(np.triu_indices(n-2,k=1),axis=1).astype(np.uint32,order='C')
            self.pairs[n]=len(ab),cl.Buffer(self.context,mf.READ_ONLY|mf.COPY_HOST_PTR,hostbuf=ab)
        count,pairs=self.pairs[n]
        buf=cl.Buffer(self.context,mf.READ_ONLY|mf.COPY_HOST_PTR,hostbuf=v)
        groups=(n+WIDTH-1)//WIDTH
        host=np.empty((min(count,MAX_TILE)*groups,4),dtype=np.uint32)
        dst=cl.Buffer(self.context,mf.WRITE_ONLY,host.nbytes)
        totals=np.zeros(4,dtype=np.uint64)
        begin=0
        while begin<count:
            size=min(count-begin,self.tile)
            event=self.kernel(self.queue,(WIDTH*groups,size),(WIDTH,1),
                         buf,pairs,np.uint32(n),np.uint32(begin),np.float64(BOUND),
                         np.float64(guard(v)),dst)
            partial=host[:size*groups]
            cl.enqueue_copy(self.queue,partial,dst,wait_for=[event],is_blocking=True)
            elapsed=1.e-9*(event.profile.end-event.profile.start)
            self.times.append(elapsed)
            totals+=partial.sum(axis=0,dtype=np.uint64)
            if elapsed>.025:
                self.tile=max(32,self.tile//2)
            # Leave gaps for an interactive desktop; only one tile is in flight.
            time.sleep(max(.002,2*elapsed))
            begin+=size
        got=tuple(map(int,totals))
        ensure(sum(got[:3])==math.comb(n,4),'GPU coverage',n,got)
        return got[:3],got[3]

    def summary(self):
        self.queue.finish()
        t=np.asarray(self.times)
        return dict(self.meta,launches=len(t),final_tile=self.tile,kernel_seconds=float(t.sum()),
                    median_kernel_ms=float(np.median(t)*1000),max_kernel_ms=float(t.max()*1000))


def selftest(gpu=None):
    rng=np.random.Generator(np.random.PCG64(101))
    cases=[np.zeros(4),np.zeros(9),np.full(12,2*TOL),np.full(12,-2*TOL),
           np.array([BOUND,0.,0.,0.]),np.array([-BOUND,0.,0.,0.]),
           np.array([np.nextafter(BOUND,math.inf),0.,0.,0.]),
           np.array([np.nextafter(-BOUND,-math.inf),0.,0.,0.]),
           np.array([2.,-2.,1.,-1.,1.,-1.,0.,0.,0.,0.])]
    cases.extend(rng.normal(size=n) for n in (5,7,12,19))
    cases.extend(rng.integers(-3,4,size=n).astype(float) for n in (6,8,13))
    for v in cases:
        exact=brute(v)
        cpu,_=cpu_counts(v)
        ensure(cpu==exact==cpu_counts(v,certify=False)[0],'synthetic CPU',cpu,exact)
        if gpu is not None:
            got,_=gpu.counts(v)
            ensure(got==exact,'synthetic GPU',got,exact)
    return len(cases)


if __name__=='__main__':
    print('CPU direct enumeration tests:', selftest())

