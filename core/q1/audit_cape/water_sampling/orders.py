"""Geometry-only order sets, independent of any measured concentrations or field rankings."""
from itertools import combinations
from fractions import Fraction as F
from math import comb,exp,erfc,sqrt,pi,fsum
from functools import lru_cache
from collections import Counter
from statistics import mean
import json
N=13
@lru_cache(None)
def universes(k):return tuple(combinations(range(N),k))
def encode(action):return '+'.join(str(i+1) for i in action)
def stringify(actions):return ';'.join(encode(q) for q in actions)
def complete(priority,k,round8=True):
    assert len(priority)==N and 0<k<N
    y=tuple(round(i,8) for i in priority) if round8 else tuple(priority)
    cutoff=sorted(y,reverse=True)[k-1]
    need={i for i,v in enumerate(y) if v>cutoff}
    tied={i for i,v in enumerate(y) if v==cutoff}
    accepted=tuple(q for q in universes(k) if need.issubset(q) and set(q)<=need|tied)
    assert len(accepted)==comb(len(tied),k-len(need))
    return accepted
def order_histogram(sets):
    counts=Counter(i for q in sets for i in q)
    return tuple(F(counts[i],len(sets)) for i in range(N))
def expected_max(y,k):
    """A separate uniform check, counting the rank of the largest value in each subset."""
    return sum((v*comb(j,k-1) for j,v in enumerate(sorted(y))),F(0))/comb(N,k)
def distribution(y,k):
    assert len(y)==N
    x={q:max(y[i] for i in q) for q in universes(k)}
    m=max(y);n=y.count(m)
    assert max(x.values())==m and sum(v==m for v in x.values())==comb(N,k)-comb(N-n,k)
    assert mean(x.values())==expected_max(y,k)
    return x
def evals(x,sets):
    m=max(x.values())
    vals=tuple(x[q] for q in sets)
    u=mean(vals)
    assert m>=u
    return dict(utility=u,regret=m-u,hit=F(sum(v==m for v in vals),len(vals)),n_actions=len(vals),
                lo=min(vals),hi=max(vals),n_distinct_utilities=len(set(vals)),n_perfect=sum(v==m for v in vals))
def z_integrals():
    sd=.45
    def prim(u):
        return u*.5*erfc(-u/(sd*sqrt(2)))+sd/sqrt(2*pi)*exp(-u*u/(2*sd**2))
    def phi(x):return .5*erfc(-x/(sd*sqrt(2)))
    cells=[]
    for a in range(6,30,4):
        b=a+4;d=7;u=22.2
        value=(prim(u-a)-prim(u-b)-prim(d-a)+prim(d-b))/4
        missed=(prim(d-a)-prim(d-b)+prim(b-u)-prim(a-u))/4
        assert abs(value+missed-1)<1e-14
        if missed<.5:value=1-missed
        def h(z):return phi(u-z)-phi(d-z)
        n=2048
        quad=(h(a)+h(b)+fsum((4 if j%2 else 2)*h(a+(b-a)*j/n) for j in range(1,n)))/(3*n)
        assert abs(value-quad)<1e-11 and 0<value<=1
        cells.append(dict(start=a,end=b,z=value,deficit=missed,z_8dp=round(value,8),check_simpson=quad))
    assert cells[1]['deficit']>cells[2]['deficit']>0 and cells[1]['z_8dp']==cells[2]['z_8dp']==1
    return cells
def static(depths,k):
    cells=z_integrals()
    z=[cells[int((d-6)//4)]['z'] for d in depths]
    mid=(F(7)+F('22.2'))/2
    families={'uniform':universes(k),'shallow':complete([-d for d in depths],k),
              'midpoint':complete([-abs(d-mid) for d in depths],k),
              'z_plus':complete(z,k),'z_minus':complete([-v for v in z],k),
              'z_plus_exact':complete(z,k,False),'z_minus_exact':complete([-v for v in z],k,False)}
    assert complete([0]*N,k)==families['uniform']
    assert len(families['midpoint'])==(2 if k==2 else 1)
    if k==2:
        assert families['midpoint']==((3,4),(4,5))
        assert families['z_plus']==tuple(combinations([2,3,4,5],2)) and families['z_plus_exact']==((4,5),)
        assert families['z_minus']==families['z_minus_exact']==((11,12),)
    return families
if __name__=='__main__':print(json.dumps(z_integrals(),indent=2))
