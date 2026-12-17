"""How large a scoring perturbation defeats every monotone utility?
Usage: python -I -B tolerance.py PATH_TO_FINISHED_STUDY/q1 --solve NEW_DIR
       python -I -B tolerance.py PATH_TO_FINISHED_STUDY/q1 --check DIR
The programme never edits the input study. No unaggregated observations are saved.
"""
from __future__ import annotations

from argparse import ArgumentParser
from datetime import date
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import lcm
from pathlib import Path
import csv, json, sys
import numpy as np

RULES = {'ZK': Q(4,1215), 'smooth': Q(1,210), 'persistence': Q(1,6)}
PAIRS = list(combinations(range(13),2))
T = 15
Q0 = Q(0)

def need(ok, what):
    if not ok: raise ArithmeticError(str(what))

def raw_data(root):
    sys.path.insert(0,str((root / 'thresholds').resolve()))
    import cape
    need(Path(cape.__file__).resolve().parent==(root/'thresholds').resolve(),'wrong adapter')
    data = cape.panels()[cape.MAIN]
    labels = tuple(r['channel'] for r in cape.rows('sampling/electrical/geometry.csv'))
    change = cape.water(labels)
    targets = [tuple(change(date.fromisoformat(v[1]),j) for j in range(13)) for v in data]
    need(len(targets)==T and all(v[2]==Q(1,T) and v[3]==tuple(max(Q0,t) for t in r)
        for r,v in zip(targets,data,strict=True)),'signed data disagree')
    return targets,{m:[v[4][m] for v in data] for m in RULES}

def breaks(targets):
    z = sorted(set(t for v in targets for t in v))
    return sorted({Q0}|{abs(r) for r in z}|{(b-a)/2 for a,b in combinations(z,2)})

def matrix(targets,law,eps):
    """M[e,t,k,i]: trial minus rival count at threshold i. k indexes the
    rival member set high; all other ports including the other member are low.
    Strict comparison; ties/randomisation are averaged after thresholding."""
    n = lcm(*(a.denominator for p in law for a in p.values()))
    low = [[max(Q0,x-eps) for x in row] for row in targets]
    high = [[max(Q0,x+eps) for x in row] for row in targets]
    grid = sorted({Q0}|{x for side in (low,high) for t in side for x in t})
    rank = {x:i for i,x in enumerate(grid)}
    M = np.empty((len(PAIRS),T,2,len(grid)),dtype=np.int32)
    index = np.arange(len(grid),dtype=int)
    for t,pr in enumerate(law):
        for j in range(13):
            v = [rank[z] for z in low[t]]
            v[j] = rank[high[t][j]]
            hits = sum(int(p*n)*(index<max(v[a],v[b])) for (a,b),p in pr.items())
            for c,e in enumerate(PAIRS):
                if j in e:
                    M[c,t,e.index(j),:] = hits - n*(index<max(v[i] for i in e))
    need(np.all(M[:,:,:,-1]==0) and np.max(np.abs(M))<=n,'integer payload')
    return M,n*T,grid

def flatten(M,c,mask):
    return M[c,np.arange(T),[(mask>>j)&1 for j in range(T)]].sum(0,dtype=np.int64)

def check(M,n,cert,stats=False):
    """Independent integer check of every upper column and each rival's
    worst simultaneous profile. No tolerance or optimizer in acceptance."""
    v = Q(cert['value'])
    p = {(int(c),int(b)):Q(q) for c,b,q in cert['opponents']}
    u = {int(i):Q(q) for i,q in cert['utility']}
    need(all(0<=c<len(PAIRS) and 0<=b<2**T for c,b in p),'invalid opponent')
    need(all(0<=i<M.shape[3] for i in u),'invalid cutoff')
    for d in (p,u):
        need(sum(d.values())==1 and min(d.values())>0,'invalid weights')
    d = lcm(*(x.denominator for x in p.values()))
    upper = [0]*M.shape[3]
    for (c,b),w in p.items():
        for i,y in enumerate(flatten(M,c,b).tolist()): upper[i]+=int(w*d)*y
    ub = Q(max(upper),d*n)
    d = lcm(*(x.denominator for x in u.values()))
    # Python integers avoid any rounding in deciding which endpoint to use.
    cols = {i:int(d*w) for i,w in u.items()}
    lower = [sum(min(sum(w*int(M[c,t,k,i]) for i,w in cols.items())
                for k in (0,1)) for t in range(T)) for c in range(len(PAIRS))]
    lb = Q(min(lower),d*n)
    need(0<=lb==v==ub<=1,('bound mismatch',lb,v,ub))
    if stats: print('exact',v,'utility',len(u),'opponents',len(p),'thresholds',len(upper))
    return v

def rational(a):
    return Q(float(a)).limit_denominator(10**7)

def solve(M,n):
    """Row generation against 78 x 2^15 pure replies. HiGHS locates candidate
    optimizers only. Exact feasibility and equality of bounds are mandatory."""
    from scipy.optimize import linprog
    from envelope import affine
    m = M.shape[3]
    members = [(i,0) for i in range(len(PAIRS))]
    rows = [flatten(M,*k) for k in members]
    seen = set(members)
    for iteration in range(300):
        A = np.array(rows,dtype=np.int64)
        f = linprog([0]*(m)+[-1],A_ub=np.c_[-A,np.ones(len(rows))],b_ub=np.zeros(len(rows)),
                  A_eq=[[1]*m+[0]],b_eq=[1],bounds=[(0,None)]*m+[(None,None)],
                  method='highs-ds',options={'dual_feasibility_tolerance':1e-10,
                  'primal_feasibility_tolerance':1e-10})
        need(f.success,f.message)
        score = M@f.x[:-1]
        added = []
        for c,a in enumerate(score):
            if a.min(axis=1).sum() < f.x[-1]-1e-9:
                mask = sum(1<<t for t,(v,w) in enumerate(a) if w<v)
                if (c,mask) not in seen: added.append((c,mask))
        if added:
            for k in added:
                seen.add(k); members.append(k); rows.append(flatten(M,*k))
            continue
        I = [int(i) for i in np.flatnonzero(-f.ineqlin.marginals>1e-11)]
        J = [int(j) for j in np.flatnonzero(f.x[:-1]>1e-11)]
        x = [rational(-f.ineqlin.marginals[i]) for i in I]
        u = [rational(f.x[j]) for j in J]
        def report(x,u):
            nonzero = [(i,v) for i,v in zip(I,x,strict=True) if v]
            pay = max(sum(w*int(A[i,j]) for i,w in nonzero) for j in range(m))
            cert = dict(value=str(pay/n),opponents=[[int(members[i][0]),int(members[i][1]),str(v)]
                           for i,v in nonzero],
                        utility=[[j,str(w)] for j,w in zip(J,u,strict=True) if w])
            if not pay: cert['utility']=[[m-1,'1']]
            check(M,n,cert)
            return cert
        try:
            return report(x,u)
        except ArithmeticError:
            # Recover pivot fractions when simple reconstruction is insufficient.
            eq = [[1]*len(I)+[0,1]]
            for j in sorted(range(m),key=lambda j:(j not in J,abs(f.lower.marginals[j]))):
                if abs(f.lower.marginals[j])<1e-8:
                    eq.append([int(A[i,j]) for i in I]+[-1,0])
            x = affine(eq,len(I)+1)[:-1]
            eq = [[1]*len(J)+[0,1]]
            for i in sorted(range(len(A)),key=lambda i:(i not in I,abs(f.ineqlin.residual[i]))):
                if abs(f.ineqlin.residual[i])<1e-8:
                    eq.append([int(A[i,j]) for j in J]+[-1,0])
            u = affine(eq,len(J)+1)[:-1]
            return report(x,u)
    raise ArithmeticError('constraint separation failed')

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('study',type=Path)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--solve',type=Path)
    g.add_argument('--check',type=Path)
    a=p.parse_args()
    z,pol=raw_data(a.study.resolve())
    gap=breaks(z)
    print('breakpoints',len(gap),'including zero and redundant values')
    if a.solve: a.solve.mkdir(exist_ok=False,parents=True)
    out=[]
    for name,law in pol.items():
        cache={}
        def compute(e):
            if e not in cache:
                M,n,G=matrix(z,law,e)
                cert=solve(M,n)
                cache[e]=cert
                print(name,str(e),'value',cert['value'],flush=True)
            return Q(cache[e]['value'])
        if a.solve:
            need(compute(Q0)==RULES[name],'zero-radius reference')
            lo,hi=0,len(gap)-1
            while hi-lo>1:
                mid=(lo+hi)//2
                if compute(gap[mid]): lo=mid
                else: hi=mid
            eps=gap[hi]
            sample=(eps+gap[lo])/2
            need(compute(eps)==0 and compute(sample)>0,'check of neighbouring interval')
            es=sorted(set([Q0,Q(1,4),Q(1,2),Q(1),gap[lo],sample,eps]))
            for e in es: compute(e)
            obj=dict(policy=name,critical=str(eps),
                     cases=[dict(epsilon=str(e),**cache[e]) for e in es])
            (a.solve/(name+'.json')).write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
        else:
            obj=json.loads((a.check/(name+'.json')).read_text(encoding='utf8'))
        need(obj['policy']==name,'policy')
        eps=Q(obj['critical'])
        prev=gap[gap.index(eps)-1]
        by={}
        for c in obj['cases']:
            e=Q(c['epsilon']); M,n,G=matrix(z,law,e)
            v=check(M,n,c)
            by[e]=v
            out.append([name,str(e),str(v),str(eps),str(len(G)),str(len(c['utility'])),
                        str(len(c['opponents']))])
        need(0<eps and by[Q0]==RULES[name] and by[eps]==0 and by[(prev+eps)/2]>0 and
             by[prev]>0,'missing certificate of first null value')
        need(all((x>=y) for x,y in zip(list(by.values()),list(by.values())[1:])),'not nested')
        print('CERTIFIED',name,'first zero radius',eps,flush=True)
    cols=['policy','epsilon_uS_cm','exact_advantage','critical_uS_cm','cutoffs',
          'active_utility','active_opponents']
    if a.solve:
        with (a.solve/'summary.csv').open('x',encoding='utf8',newline='') as h:
            csv.writer(h,lineterminator='\n').writerows([cols]+out)
    else:
        with (a.check/'summary.csv').open(encoding='utf8',newline='') as h:
            need(list(csv.reader(h))==[cols]+out,'summary differs from exact recheck')
    print('PASS:',len(out),'exact cases, 78 pairs, 15 targets, joint perturbations.')
if __name__=='__main__':main()
