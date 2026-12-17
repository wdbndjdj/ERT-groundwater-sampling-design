"""Threshold values of a schedule relative to the convex hull of fixed pairs.

Compute all empirical exceedance rates exactly. HiGHS only locates the
active support. Exact rational primal and dual feasible strategies must
have EQUAL objectives at every accepted optimum. No rounded certificate.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from hashlib import sha256
import csv,json,argparse
import numpy as np
from scipy.optimize import linprog

HERE=Path(__file__).resolve().parent
ZERO=F(0)
ONE=F(1)
PIN='45b777198ac49b3366a7ce9b2ab7f34f0cfd0b650133ca4561b0c29a2dde563e'
def need(ok,why):
    if not ok:raise ArithmeticError(why)
def ar(x):
    return np.asarray(x,dtype=float)
def dot(x,y):
    return sum((a*b for a,b in zip(x,y,strict=True) if a and b),ZERO)
def affine(rows,n):
    """Greedy independent equations, followed by backward substitution."""
    piv={}
    for raw in rows:
        line=list(map(F,raw))
        need(len(line)==n+1,'equation has wrong size')
        for i in range(n):
            v=line[i]
            if not v:continue
            if i not in piv:
                piv[i]=[z/v for z in line]
                break
            row=piv[i]
            line=[z-v*t for z,t in zip(line,row,strict=True)]
        if len(piv)==n:break
    need(len(piv)==n,'insufficient independent active constraints')
    ans=[ZERO]*n
    for i in reversed(range(n)):ans[i]=piv[i][-1]-dot(piv[i][:-1],ans)
    return ans

def curve(dist,levels):
    weight=sum(dist.values(),ZERO)
    need(not set(dist)-set(levels),'lost breakpoint')
    vals=[]
    for s in levels:
        weight-=dist.get(s,ZERO)
        vals.append(weight)
    return vals
def integral(v,levels):
    return sum((v[i]*(t-s) for i,(s,t) in enumerate(zip(levels,levels[1:]))),ZERO)
def tables(records):
    n=len(records[0][3])
    pairs=list(combinations(range(n),2))
    sites=sorted({t[0] for t in records})
    policies=list(records[0][4])
    need(len(records)==len({(w,d) for w,d,*_ in records}),'duplicate occasion')
    levels=sorted({ZERO}|{z for _,_,_,y,_ in records for z in y})
    A={w:{p:Counter() for p in pairs} for w in sites}
    R={p:Counter() for p in policies}
    top=Counter()
    for w,d,wt,y,law in records:
        need(isinstance(wt,F) and wt>0 and len(y)==n and all(isinstance(a,F) and a>=0 for a in y),'weight or response')
        need(set(law)==set(policies),'different selection rules')
        top[max(y)]+=wt
        pay={(i,j):max(y[i],y[j]) for i,j in pairs}
        for e,v in pay.items():A[w][e][v]+=wt
        for p,x in law.items():
            need(sum(x.values(),ZERO)==1 and all(isinstance(a,F) and a>=0 for a in x.values()),'non-probability '+p)
            for e,a in x.items():R[p][pay[e]]+=wt*a
    need(sum(top.values())==1,'weights must sum to one')
    def check(dist):
        v=curve(dist,levels)
        need(v[-1]==0 and all(ZERO<=b<=a<=1 for a,b in zip(v,v[1:])),'invalid response curve')
        need(integral(v,levels)==sum((a*b for a,b in dist.items()),ZERO),'area identity')
        return v
    cap=check(top)
    upd={p:check(dist) for p,dist in R.items()}
    alt=[[check(A[w][e]) for e in pairs] for w in sites]
    common=[[check(sum((A[w][e] for w in sites),Counter())) for e in pairs]]
    need(all(all(x<=a for x,a in zip(h,cap,strict=True)) for h in upd.values()),'larger than all-port frequency')
    return levels,cap,upd,pairs,sites,common,alt

def game(h,groups):
    """No averaging of concentrations across alternative pairs."""
    cols=sum(groups,[])
    m=len(h);n=len(cols)
    edges=list(zip(*cols,strict=True))
    ranges=[];a=0
    for block in groups:ranges.append(range(a,a+len(block)));a+=len(block)
    blocks=[[int(i in b) for i in range(n)] for b in ranges]
    highest=[sum(max(row[i] for i in b) for b in ranges) for row in edges]
    pure=max(x-y for x,y in zip(h,highest,strict=True))
    # Dominance counts for unmixed choices. In the six-well panel there are 3**6.
    # Only floating operations in this module that affect a search are in linprog.
    dominators=[];pure_best=ONE
    # Scale to integers for all enumeration; use Python ints to avoid overflows.
    from math import lcm
    den=lcm(*(x.denominator for x in h),*(x.denominator for row in edges for x in row))
    matrix=[[int(v*den) for v in row] for row in edges]
    hx=[int(v*den) for v in h]
    for choice in product(*ranges):
        defect=max(ht-sum(row[j] for j in choice) for row,ht in zip(matrix,hx,strict=True))
        need(defect>=0,'omitted terminal threshold')
        if not defect:dominators.append(choice)
        pure_best=min(pure_best,F(defect,den))
    if dominators:
        x={k:ONE for k in dominators[0]};v={m-1:ONE}
    else:
        result=linprog([0]*n+[1],A_ub=np.c_[-ar(edges),-np.ones(m)],b_ub=-ar(h),
              A_eq=np.c_[ar(blocks),np.zeros(len(blocks))],b_eq=np.ones(len(blocks)),
              bounds=[(0,None)]*n+[(None,None)],method='highs-ds',
              options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
        need(result.success,'linear programme: '+result.message)
        S=[k for k,val in enumerate(result.x[:n]) if val>1e-12]
        L=[j for j,val in enumerate(result.ineqlin.marginals) if val< -1e-12]
        # Equality rows first, then binding rows with positive dual cost, then other active constraints.
        rhs=[[b[k] for k in S]+[0,1] for b in blocks]
        for j in sorted(range(m),key=lambda t:(t not in L,abs(result.ineqlin.residual[t]))):
            if result.ineqlin.residual[j]<1e-8:
                rhs.append([edges[j][k] for k in S]+[1,h[j]])
        sol=affine(rhs,len(S)+1)
        x={k:q for k,q in zip(S,sol[:-1],strict=True) if q}
        if sol[-1]==0:v={m-1:ONE}
        else:
            equations=[[1]*len(L)+[1]]
            for b in ranges:
                first=next(k for k in b if k in x)
                for k in b:
                    if k!=first and k in x:equations.append([edges[j][k]-edges[j][first] for j in L]+[0])
            for b in ranges:
                first=next(k for k in b if k in x)
                for k in b:
                    if k not in x and abs(result.lower.marginals[k])<1e-9:
                        equations.append([edges[j][k]-edges[j][first] for j in L]+[0])
            v={j:q for j,q in zip(L,affine(equations,len(L)),strict=True) if q}
    need(all(q>0 for q in x.values()) and all(sum(x.get(k,ZERO) for k in b)==1 for b in ranges),'primal feasibility')
    need(all(q>0 for q in v.values()) and sum(v.values())==1,'dual feasibility')
    err=[a-sum(z*row[k] for k,z in x.items()) for a,row in zip(h,edges,strict=True)]
    upper=max(err)
    value=lambda col:sum((col[j]*q for j,q in v.items()),ZERO)
    lower=value(h)-sum(max(value(col) for col in block) for block in groups)
    need(ZERO<=pure<=lower==upper<=pure_best<=1,('exact minimax check',pure,lower,upper,pure_best))
    need(all(err[j]==upper for j in v),'dual complementary slackness')
    need(all(value(cols[k])==max(value(cols[i]) for i in b) for b in ranges for k in b if k in x),'primal complementary slackness')
    return dict(D=upper,pure_threshold=pure,best_single_rule=pure_best,dominating=len(dominators),
                strategy=x,utility=v,dominators=dominators),highest

def panel(name,records):
    s,ceil,adapt,pairs,sites,common,alt=tables(records)
    sets={'common':common}
    if len(sites)>1:sets['by_well']=alt
    summary=[];proof={};curves={'threshold':s,'maximum':ceil,**adapt}
    for mode,groups in sets.items():
        proof[mode]={}
        best=sum(max(integral(col,s) for col in g) for g in groups)
        for p,h in adapt.items():
            cert,env=game(h,groups)
            curves['best_'+mode]=env
            proof[mode][p]=cert
            short=integral([a-z for a,z in zip(ceil,h,strict=True)],s)
            need(short==integral(ceil,s)-integral(h,s),'loss area')
            summary.append(dict(panel=name,fixed=mode,policy=p,occasions=len(records),wells=len(sites),thresholds=len(s),
                shortfall=float(short),best_fixed_shortfall=float(integral(ceil,s)-best),
                fixed_pure_dominators=cert['dominating'],minimum_pure_deficit=float(cert['best_single_rule']),
                best_threshold_advantage=float(cert['pure_threshold']),D=float(cert['D']),exact_D=str(cert['D'])))
    proof.update(levels=s,sites=sites,pairs=pairs,threshold_convention='strictly greater; zero-based indices')
    return summary,proof,curves

def save(file,rows):
    with file.open('x',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader();writer.writerows(rows)
def self_test():
    # Two thresholds prefer different static pairs. No pure threshold wins,
    # yet a mixture of thresholds strictly favours the schedule.
    q=lambda a,b:[F(a,10),F(b,10),ZERO]
    fixed=[[q(10,0),q(4,4)]]
    c,_=game(q(8,3),fixed)
    need(c['D']==F(1,10) and c['pure_threshold']==0,'two-threshold example')
    c,_=game(q(7,2),fixed)
    need(c['D']==0 and c['dominating']==0,'mixture only')
    c,_=game(q(4,4),fixed)
    need(c['D']==0 and c['dominating']==1,'pure match')
    need(curve({ZERO:F(1,2),ONE:F(1,2)},[ZERO,ONE])==[F(1,2),ZERO],'endpoint')
    print('PASS pure match, mixture only, positive dual gap, endpoints',flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--sources',nargs='+',choices=['cape','tank','rifle'],default=['cape','tank','rifle'])
    a=p.parse_args()
    need(sha256((HERE.parent/'protocols/16_thresholds.md').read_bytes()).hexdigest()==PIN,'protocol')
    self_test()
    a.out.mkdir(parents=True,exist_ok=False)
    full=[]
    for source in a.sources:
        mod=__import__(source)
        for name,data in mod.panels().items():
            print('SOLVE',name,len(data),flush=True)
            results,proof,curves=panel(name,data)
            full.extend(results)
            (a.out/(name+'.json')).write_text(json.dumps(proof,default=str,indent=2)+'\n',encoding='utf8',newline='\n')
            save(a.out/(name+'.csv'),[dict(zip(curves,t,strict=True)) for t in zip(*curves.values(),strict=True)])
            for r in results:print(name,r['fixed'],r['policy'],r['fixed_pure_dominators'],r['best_threshold_advantage'],r['exact_D'],flush=True)
    save(a.out/'summary.csv',full)
    print('PASS',len(full),'sets of rational primal/dual certificates; area and dominance checked.')
if __name__=='__main__':main()
