"""Pair-only controllers. No file I/O, outcome table, objective, oracle or tuning arguments."""
from collections import Counter
from datetime import timedelta
from fractions import Fraction
from itertools import combinations

ONE=timedelta(days=1)
CLOCKS=("strict","close")

def require(ok,label):
    if not ok:raise ValueError(label)

def calendar(days,clock):
    require(clock in CLOCKS and days==sorted(set(days)),"Chronology")
    for i,d in enumerate(days):
        take=[j for j in range(i) if days[j]+ONE<d or (clock=="close" and days[j]+ONE==d)]
        parent=take[-1] if take else None
        require((parent is None and i<=1) or parent in (i-1,i-2),"More than one pending visit")
        yield parent

def update(ports,pair,changes):
    """Signed comparison, not clipped. Counts have denominator 2*(n-1)."""
    require(len(changes)==len(pair)==2 and pair[0]<pair[1] and set(pair)<=set(ports),"Visited pair")
    x,y=changes
    winner=[pair[0]] if x>y else ([pair[1]] if y>x else list(pair))
    mass=Counter()
    for keep in winner:
        for other in ports:
            if keep!=other:
                mass[tuple(sorted((keep,other)))]+=2//len(winner)
    require(sum(mass.values())==2*(len(ports)-1),"Transition mass")
    return mass

def uniform(ports):
    return Counter({p:1 for p in combinations(ports,2)})

def propagate(days,ports,clock,read_pair):
    """Exact enumeration with merging. State at i contains pairs for i-2 and i-1.

    A selected pair affects this decision only through the latest released visit.
    Earlier histories with identical state have identical continuation kernels.
    Integer weights count all equiprobable elementary outcomes; no simulations.
    """
    law=uniform(ports)
    state=Counter({(None,p):a for p,a in law.items()})
    denominator=sum(law.values())
    packet=2*(len(ports)-1)
    results=[];ledger=[]
    for i,j in enumerate(calendar(days,clock)):
        cache={};ties=0
        if i:
            new=Counter()
            for (older,later),weight in state.items():
                if j is None:
                    new[later,later]+=weight
                    continue
                pair=later if j==i-1 else older
                require(pair is not None,"Missing ancestor")
                if pair not in cache:
                    observed=read_pair(i,j,pair)
                    cache[pair]=update(ports,pair,observed)
                    ties+=int(observed[0]==observed[1])
                for action,num in cache[pair].items():
                    new[later,action]+=weight*num
            state=new
            if j is not None:denominator*=packet
        require(sum(state.values())==denominator and min(state.values())>=1,"Lost paths")
        current=Counter()
        for (_,pair),mass in state.items():
            current[pair]+=mass
        results.append(current)
        ledger.append((len(state),denominator,len(current),len(cache),ties))
    return results,ledger

def ancestor_check(days,ports,clock,read_pair,laws):
    """Independent marginal check: mix winning-port probabilities, not joint states."""
    n=len(ports);count=n*(n-1)//2
    sets=list(combinations(ports,2))
    answer=[]
    for i,d in enumerate(days):
        j=i-1
        if clock=="strict" and j>=0 and (d-days[j]).days==1:
            j-=1
        if j<0:
            dist={p:Fraction(1,count) for p in sets}
        else:
            keep=Counter()
            for pair,value in answer[j].items():
                x,y=read_pair(i,j,pair)
                if x==y:
                    for a in pair:keep[a]+=value/2
                else:
                    keep[pair[int(y>x)]]+=value
            dist={(a,b):(keep[a]+keep[b])/(n-1) for a,b in sets if keep[a]+keep[b]}
        require(sum(dist.values())==1,"Ancestor normalization")
        mass=sum(laws[i].values())
        require(dist=={p:Fraction(m,mass) for p,m in laws[i].items()},"Ancestor disagreement")
        answer.append(dist)

def checks(days):
    """Synthetic path expansion, lost-member eligibility, clocks and unavailable-data guards."""
    ports=(0,1,2,3)
    require(update(ports,(0,1),(-1,-2))==Counter({(0,1):2,(0,2):2,(0,3):2}),"Signed negative change")
    require(update(ports,(0,1),(2,2))==Counter({(0,1):2,(0,2):1,(0,3):1,(1,2):1,(1,3):1}),"Uniform ties")
    info={}
    for clock in CLOCKS:
        equal,_=propagate(days,ports,clock,lambda i,j,pair:(0,0))
        require(all(len(x)==6 and len(set(x.values()))==1 for x in equal),"All-tie exchangeability")
        short=[days[0]+ONE*k for k in (0,1,2,4,6)]
        def synthetic(i,j,pair):
            return tuple((p*(j+3)+j)%5-2 for p in pair)
        laws,_=propagate(short,ports,clock,synthetic)
        histories=[(pair,) for pair in combinations(ports,2)]
        # No state merging in this check: enumerate every finite path explicitly.
        for i in range(1,len(short)):
            old=histories;histories=[]
            for path in old:
                options=[k for k in range(i) if (short[i]-short[k]).days>=1+(clock=="strict")]
                if not options:
                    histories.append(path+(path[0],))
                    continue
                j=max(options);pair=path[j]
                observed=synthetic(i,j,pair)
                for coin in [0,1]:
                    winner=pair[coin] if observed[0]==observed[1] else pair[int(observed[1]>observed[0])]
                    for a in ports:
                        if a!=winner:histories.append(path+(tuple(sorted((winner,a))),))
            require(Counter(p[-1] for p in histories)==laws[i],"Explicit path count")
        # Future perturbation on the complete schedule, different old-day ports outside a test history.
        origin=days[5]
        def poison(i,j,p):
            if days[j]+ONE>=origin+(ONE if clock=="close" else timedelta(0)):
                return (10**8,-10**8)
            return synthetic(i,j,p)
        base,_=propagate(days,ports,clock,synthetic)
        perturbed,_=propagate(days,ports,clock,poison)
        require(base[:6]==perturbed[:6] and base[6:]!=perturbed[6:],"Future perturbation")
        guard={0:-1,1:-2}
        class SelectedOnly(dict):
            def __getitem__(self,x):
                require(x in (0,1),"Unobserved port requested")
                return super().__getitem__(x)
        scope=SelectedOnly(guard)
        pair=(0,1)
        a=update(ports,pair,tuple(scope[p] for p in pair))
        scope.update({2:10**9,3:-10**9})
        require(a==update(ports,pair,tuple(scope[p] for p in pair)),"Unvisited perturbation")
        info[clock]=dict(explicit_5_visit_paths=len(histories),tie_uniform_all_visits=True,
                         inaccessible_ports_checked=True,future_perturbation_prefix=6)
    return info
