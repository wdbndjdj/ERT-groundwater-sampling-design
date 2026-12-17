"""Read-only standard-library audit of published electrical summary tables.

Usage: python check_release.py [path/to/sampling]
No raw measurements, individual keys, fitting modules, or water outcomes.
"""
import argparse,csv,hashlib,json
from fractions import Fraction
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path

BUDGETS=(1,2,4)
PAIRS=list(combinations(range(13),2))

def require(ok,message):
    if not ok:
        raise ValueError(message)

def data(root,stage,names):
    base=root/stage
    manifest=json.loads((base/"lock.json").read_bytes())["files"]
    result={}
    for name in names:
        f=base/(name+".csv")
        require(hashlib.sha256(f.read_bytes()).hexdigest()==manifest[f.name],"Digest: "+str(f))
        with f.open(encoding="utf-8-sig",newline="") as inp:
            result[name]=list(csv.DictReader(inp))
    return result

def integer(v):
    return tuple(round(x*10**8) for x in v)

def tag(x):
    return (x>0)-(x<0)

def pairs(v):
    return tuple(tag(v[i]-v[j]) for i,j in PAIRS)

def allowed(v,k):
    # A k-subset is optimal iff its total is the sum of the k largest entries.
    target=sum(sorted(v,reverse=True)[:k])
    return frozenset(ids for ids in combinations(range(len(v)),k) if sum(v[i] for i in ids)==target)

def completions(row):
    items=json.loads(row["sets"])
    value=frozenset(tuple(i) for i in items)
    require(len(value)==len(items)==int(row["n_sets"]),"Multiplicity")
    return value

def profiles(tables,names,models):
    daily={}
    bydate=defaultdict(list)
    for row in tables["profiles"]:
        bydate[row["date"],row["model"]].append([float(row[n]) for n in names])
    require(len(tables["profiles"])==30*models,"Survey coverage")
    for row in tables["dates"]:
        key=(row["date"],row["model"])
        records=bydate[key]
        require(len(records)==int(row["n_surveys"]) and key not in daily,"Date weights")
        v=tuple(float(row[n]) for n in names)
        average=tuple(sum(x)/len(x) for x in zip(*records))
        require(max(abs(x-y) for x,y in zip(v,average))<1e-12 and integer(v)==integer(average),"Date means")
        daily[key]=v
    require(len(daily)==len(bydate)==15*models,"Calendar coverage")
    return daily

def audit_unsplit(daily,ref,rank):
    registry={(r["date"],r["model"]):r for r in rank}
    require(len(registry)==45,"Ranks")
    totals={"B_K_F":Counter(),"all_seven":Counter()}
    for key,v in daily.items():
        raw,rounded=pairs(v),pairs(integer(v))
        categories=["all_seven"]
        if key[1] in ("B","K","F"):
            categories.append("B_K_F")
            r=registry[key]
            s=int(r["sign"])
            require(s in (-1,0,1) and int(r["order_differences"])==0,"Rounded rank claim")
            require(raw==tuple(s*k for k in pairs(ref)),"Unrounded interval ranks")
            require(rounded==tuple(s*k for k in pairs(integer(ref))),"Rounded interval ranks")
            require(len(set(v))==6 and len(set(integer(v)))==5,"Level collapse")
        for c in categories:
            x=totals[c]
            x["groups"]+=1
            x["comparisons"]+=len(PAIRS)
            x["merged"]+=sum(a!=0 and b==0 for a,b in zip(raw,rounded))
            x["reversed"]+=sum(a*b<0 for a,b in zip(raw,rounded))
            x["split"]+=sum(a==0 and b!=0 for a,b in zip(raw,rounded))
            for k in BUDGETS:
                # Exact ranking equivalence by ordinal tiers; avoid float summation near ties.
                order={level:i for i,level in enumerate(sorted(set(v)))}
                x["changed_k"+str(k)]+=int(allowed(tuple(order[a] for a in v),k)!=allowed(integer(v),k))
    require((totals["B_K_F"]["merged"],totals["all_seven"]["merged"])==(180,200),"Merger count")
    return totals

def directions(xy):
    # Decompose the two half-planes x = +/- 1 by exact rational y/x breakpoints.
    # This archive has pairs with common second coordinates but unequal first
    # coordinates, hence both vertical axes are also rays, not sector interiors.
    slopes=set()
    vertical=False
    for (a,b),(c,d) in combinations(xy,2):
        if d!=b:
            slopes.add(Fraction(a-c,d-b))
        elif a!=c:
            vertical=True
    require(vertical and slopes,"Chart coverage")
    knots=sorted(slopes)
    mid=[knots[0]-1,*[(a+b)/2 for a,b in zip(knots,knots[1:])],knots[-1]+1]
    for s in (-1,1):
        yield "ray",(0,s)
        for kind,grid in (("ray",knots),("sector",mid)):
            for t in grid:
                yield kind,(s*t.denominator,s*t.numerator)
    yield "origin",(0,0)

def check_catalogue(xy,ref,catalogue,dates,actions):
    directions_list=list(directions(xy))
    counts=Counter(t for t,v in directions_list)
    bank=defaultdict(dict);registry={};results={}
    for k in BUDGETS:
        for t,(x,y) in directions_list:
            score=[a*x+b*y for a,b in xy]
            bank[k].setdefault(allowed(score,k),Counter())[t]+=1
        old={allowed(tuple(s*z for z in integer(ref)),k) for s in (-1,0,1)}
        require(old<=set(bank[k]),"Original policies nested")
        for row in catalogue:
            if int(row["k"])!=k:
                continue
            sets=completions(row)
            key=k,int(row["policy"])
            require(key not in registry and sets in bank[k],"Policy identity")
            registry[key]=sets
            histogram=bank[k][sets]
            require(tuple(histogram[c] for c in ["ray","sector","origin"])==
                    tuple(int(row[c]) for c in ["n_rays","n_sectors","origin"]),"Region counts")
            require((sets in old)==bool(int(row["also_unsplit"])),"Nested membership")
        require(set(bank[k])=={v for (b,j),v in registry.items() if b==k},"Policy coverage")
        results[k]=len(bank[k])
    require(len(catalogue)==sum(results.values()),"No duplicate policies")
    used=set()
    for row in actions:
        key=row["date"],row["model"]
        budget=int(row["k"])
        identity=key,budget
        require(identity not in used,"Duplicate action")
        used.add(identity)
        predicted=allowed(integer(dates[key]),budget)
        require(predicted==completions(row)==registry[budget,int(row["policy"])],"Daily tie completion")
    require(len(used)==len(dates)*len(BUDGETS)==180,"Observed actions")
    return dict(cells=counts,policies=results,nested=True,observed=len(used))

def run(root):
    main=data(root,"electrical",["geometry","profiles","dates","rank"])
    depth=data(root,"depth",["features","catalogue","profiles","dates","actions"])
    names=[v["channel"] for v in main["geometry"]]
    ref=[float(v["vertical"]) for v in main["geometry"]]
    xy=[integer((float(v["z1"]),float(v["z2"]))) for v in depth["features"]]
    require(len(names)==13 and names==[v["port"] for v in depth["features"]],"Names")
    require(ref==[float(v["unsplit"]) for v in depth["features"]],"Features")
    first=profiles(main,names,7)
    second=profiles(depth,names,4)
    require(all(integer(v)==integer(first[key]) for key,v in second.items() if key[1] in ("B","K")),"Baseline transfer")
    print(json.dumps({"07_08":audit_unsplit(first,ref,main["rank"]),
          "09":check_catalogue(xy,ref,depth["catalogue"],second,depth["actions"])},indent=2))

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("sampling",nargs="?",type=Path,default=Path(__file__).resolve().parents[1]/"sampling")
    run(ap.parse_args().sampling)
