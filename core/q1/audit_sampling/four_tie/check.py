"""Protocol 13 data check. Standard library, the pinned BIFF8 reader and original XLS.

python -I -B -S check.py --q1 Q1_DIRECTORY --out NEW_DIRECTORY
No production score, water export, per-date output or optimization package.
"""
import argparse, csv, hashlib, json, math, sys
from collections import Counter, defaultdict
from datetime import date, datetime, timedelta
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import median

PINS = {"external_na/raw/MLSdata2002.xls":"5eda3afd0fa636ae81dbb04bec9a469ebfc635b5beb573ad344b03c2edd9bb8f",
        "external_na/biff8_read.py":"d44fdcbf8ac7a8a42b6a2fe1345b5805c09ec5f31e7fe619ebb3d62975d306fb",
        "sampling/depth/dates.csv":"f52e5fec6b3746fddb075131a3f1da22448e51a662ea0e44927c9bbed299d40c",
        "protocols/13_completions.md":"01aa20d9c54adcd237f926b7dcd98ccb70d10d0723fd7355c08642e94637cc62"}
I = tuple(range(4))
E = tuple(combinations(I,2))
C = tuple((a,b) for a,b in combinations(range(6),2) if set(E[a]).isdisjoint(E[b]))
HALF = F(1,2)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def avg(xs):
    x = list(xs)
    return sum(x,F(0))/len(x)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def fmt(f):
    return format(float(f),".12g")


def write(path, records):
    with path.open("x",encoding="utf-8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(records[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    with path.open(encoding="utf-8",newline="") as f:
        require(list(csv.DictReader(f)) == [{k:str(v) for k,v in r.items()} for r in records],"Readback")


def electrical(q):
    # This is the only action input: no previous action, utility or comparator lookup.
    with (q/"sampling/depth/dates.csv").open(encoding="utf-8-sig",newline="") as f:
        rows = csv.DictReader(f)
        ports = [p for p in rows.fieldnames if p.startswith("mls_")]
        require(len(ports)==13,"Electrical domain")
        scores = {}
        for r in rows:
            if r["model"] not in ("K","Z"):
                continue
            key = date.fromisoformat(r["date"]),r["model"]
            require(key not in scores,"Duplicate profile")
            scores[key] = tuple(round(float(r[p])*10**8) for p in ports)
    days = [date(2002,7,16)+timedelta(days=j) for j in (*range(11),12,14,16,18)]
    require(set(scores)=={(d,m) for d in days for m in ("K","Z")},"Calendar")
    pools = {tuple(i for i,x in enumerate(scores[d,"K"]) if x==max(scores[d,"K"])) for d in days}
    require(len(pools)==1,"Nonstationary tie")
    pool, = pools
    require(len(pool)==4 and len(E)==6 and len(C)==3,"Four-port tie")
    z = {}
    for d in days:
        s = scores[d,"Z"]
        best = sorted(s,reverse=True)[:2]
        z[d] = [e for e in combinations(range(13),2) if sorted([s[i] for i in e],reverse=True)==best]
        require(len(z[d])==1,"Z action not unique")
    return ports,days,pool,z


def water(q,ports,days,pool):
    # Read the original BIFF workbook directly, not the exported water table.
    sys.path.insert(0,str(q/"external_na"))
    import biff8_read as reader
    require(Path(reader.__file__).resolve()==(q/"external_na/biff8_read.py").resolve(),"Reader")
    raw = (q/"external_na/raw/MLSdata2002.xls").read_bytes()
    sheets = reader.sheets(reader.workbook_bytes(raw))
    j, = [i for i,(name,_) in enumerate(sheets) if name=="data"]
    data = reader.worksheet(raw,j)
    require(len(data)==233 and data[1][:4]==["MO","DY","HR","MIN"],"Workbook shape")
    require(raw.count("SpC, in uS/cm".encode("utf-16le"))==2,"Unit")
    cols = [c for c in range(6,21) if 6<=data[0][c]<=30]
    require(["mls_"+data[1][c] for c in cols]==ports,"Port labels")
    depths = [format(data[0][cols[i]],".2f") for i in pool]
    require(depths==["10.85","12.77","14.61","16.43"],"Tie depths")
    obs = defaultdict(list)
    ticks = []
    for row in data[2:]:
        require(all(int(x)==x for x in row[:4]),"Date cell")
        moment = datetime(2002,*map(int,row[:4]))
        ticks.append(moment)
        obs[moment.date()].append(row)
    require(ticks==sorted(set(ticks)),"Duplicate or reversed time")
    def measurements(rows,c):
        return [F(str(row[c])) for row in rows if row[c] not in (None,"NaN")]
    pre = [r for d,rows in obs.items() if date(2002,7,11)<=d<=date(2002,7,15) for r in rows]
    base = [measurements(pre,c) for c in cols]
    require({len(v) for v in base}=={5},"Pre-salt coverage")
    increases = []
    for d in days:
        target = obs[d+timedelta(days=1)]
        readings = [measurements(target,c) for c in cols]
        require(all(readings),"Missing target")
        increases.append(tuple(max(F(0),median(u)-median(b)) for u,b in zip(readings,base,strict=True)))
    return depths,increases


# Exact primal active-set enumeration. No complementary-pair bound is assumed.
# Constraint rows represent a.x <= b, with b in the last column.
def integer_row(r):
    lcm = math.lcm(*(F(v).denominator for v in r))
    a = [int(v*lcm) for v in r]
    g = math.gcd(*a) or 1
    return [v//g for v in a]


def solve(matrix):
    t = list(matrix)
    for i in range(len(t)):
        k = next((k for k in range(i,len(t)) if t[k][i]),None)
        if k is None:
            return None
        t[k],t[i] = t[i],t[k]
        for j,v in enumerate(t):
            if j==i or not v[i]:
                continue
            w = [a*t[i][i]-b*v[i] for a,b in zip(v,t[i])]
            g = math.gcd(*w) or 1
            t[j] = [x//g for x in w]
    return tuple(F(r[-1],r[j]) for j,r in enumerate(t))


def vertices(cap=None, costs=None, reference=None):
    # Fixed cap: six pair probabilities. Otherwise add d as a seventh
    # variable and impose equality with the observed Z mean shortfall.
    variable = cap is None
    n = 6+int(variable)
    eq = [[1]*6 + [0]*int(variable)+[1]]
    le = [[-int(i==e) for i in range(n)]+[0] for e in range(6)]
    if variable:
        eq.append([*costs,0,reference])
        le.extend([[0]*6+[-1,0],[0]*6+[1,HALF]])
    for j in I:
        for sign in (-1,1):
            lhs = [sign*int(j in pair) for pair in E]
            le.append(lhs+([-1,sign*HALF] if variable else [sign*HALF+cap]))
    eq,le = [integer_row(r) for r in eq],[integer_row(r) for r in le]
    found = set()
    for active in combinations(le,n-len(eq)):
        v = solve([*eq,*active])
        if v is None or v in found:
            continue
        scale = math.lcm(*(p.denominator for p in v))
        h = tuple(int(scale*x) for x in v)
        if all(dot(r[:-1],h)<=r[-1]*scale for r in le):
            require(all(dot(r[:-1],h)==r[-1]*scale for r in eq),"Active-set equality")
            found.add(v)
    require(found,"No feasible vertices")
    return sorted(found)


def evaluate(depths,days,pool,z,values,out):
    def loss(x,pair):
        return max(x)-max(x[j] for j in pair)
    def pair_name(e):
        return "+".join(depths[j] for j in E[e])
    costs = [tuple(loss(x,[pool[i] for i in e]) for e in E) for x in values]
    balanced = [tuple((r[e]+r[f])/2 for e,f in C) for r in costs]
    z_day = [avg(loss(x,e) for e in z[d]) for d,x in zip(days,values,strict=True)]
    require(all(r[0]==v for r,v in zip(costs,z_day)),"Z versus upper series")
    Z = avg(z_day)
    K = avg(avg(r) for r in costs)
    oracle = avg(max(x) for x in values)
    require(K==F(6871,90) and Z==F(1367,30) and oracle==F(3608,15),"Original anchors")
    require(all(avg(x)==avg(y) for x,y in zip(costs,balanced)),"Six-way decomposition")
    c = tuple(map(avg,zip(*costs)))
    proof = []
    aggregate = {}
    for name,mat,labels in (("pair",costs,[pair_name(i) for i in range(6)]),
                             ("equal_complements",balanced,[pair_name(e)+" | "+pair_name(f) for e,f in C])):
        means = tuple(map(avg,zip(*mat)))
        for i,(label,mean) in enumerate(zip(labels,means)):
            proof.append(dict(kind=name,depths_m=label,mean_shortfall=fmt(mean),exact_shortfall=str(mean),
                mean_utility=fmt(oracle-mean),optimal_days_including_ties=sum(r[i]==min(r) for r in mat),
                uniquely_optimal_days=sum(r[i]==min(r) and r.count(min(r))==1 for r in mat)))
        aggregate[name] = {"fixed_min":str(min(means)),"fixed_max":str(max(means)),
            "per_date_min_mean":str(avg(min(r) for r in mat)),"per_date_max_mean":str(avg(max(r) for r in mat)),
            "multiplicity_of_daily_min":dict(sorted(Counter(str(r.count(min(r))) for r in mat).items()))}
    write(out/"choices.csv",proof)
    levels = vertices(costs=c,reference=Z)
    dstar = min(p[-1] for p in levels)
    match = [p[:-1] for p in levels if p[-1]==dstar]
    inc = [tuple(sum(p[h] for h,e in enumerate(E) if j in e) for j in I) for p in match]
    require(all(dot(p,c)==Z for p in match) and all(max(abs(x-HALF) for x in v)==dstar for v in inc),
            "Minimum-deviation witness")
    table = []
    for d in sorted({F(i,20) for i in (0,1,2,4,5,8,10)} | {dstar}):
        v = vertices(cap=d)
        mn,mx = min(dot(p,c) for p in v),max(dot(p,c) for p in v)
        r1 = avg(min(dot(p,r) for p in v) for r in costs)
        r2 = avg(max(dot(p,r) for p in v) for r in costs)
        if d in (0,HALF):
            ref = aggregate["pair" if d else "equal_complements"]
            require([str(x) for x in (mn,mx,r1,r2)]==[ref[k] for k in
                    ("fixed_min","fixed_max","per_date_min_mean","per_date_max_mean")],"LP endpoint")
        require((mn>Z if d<dstar else mn==Z if d==dstar else mn<Z),"Threshold bracket")
        table.append(dict(deviation=fmt(d),deviation_exact=str(d),vertices=len(v),
                          fixed_min=fmt(mn),fixed_max=fmt(mx),per_date_min_mean=fmt(r1),per_date_max_mean=fmt(r2),
                          fixed_min_exact=str(mn),fixed_max_exact=str(mx),
                          per_date_min_exact=str(r1),per_date_max_exact=str(r2)))
    write(out/"deviation.csv",table)
    report = dict(input_sha256=PINS,dates=len(days),calendar_lag=1,ports=13,calibration_n=5,
        tie_depths_m=depths,unit="microSiemens per centimetre",mean_oracle=str(oracle),
        uniform_K=str(K),fitted_Z=str(Z),Z_upper_rewards_equal=True,range_checks=aggregate,
        min_fixed_deviation_to_match_Z=str(dstar),decimal=float(dstar),match_vertices=len(match),
        pair_order=[pair_name(i) for i in range(6)],matching_pair_probabilities=[list(map(str,p)) for p in match],
        matching_port_inclusions=[list(map(str,p)) for p in inc],sha256={k:sha(out/k) for k in ("choices.csv","deviation.csv")})
    dest = out/"checks.json"
    dest.write_bytes((json.dumps(report,indent=2,sort_keys=True)+"\n").encode())
    require(json.loads(dest.read_bytes())==report,"JSON readback")
    print(json.dumps(report,sort_keys=True))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--q1",type=Path,default=Path(__file__).resolve().parents[2])
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    q=args.q1.resolve()
    require(__debug__,"Run without -O to preserve BIFF parser checks")
    require(all(sha(q/f)==h for f,h in PINS.items()),"Input hash")
    ports,days,pool,z=electrical(q)
    depths,values=water(q,ports,days,pool)
    args.out.mkdir(exist_ok=False,parents=True)
    evaluate(depths,days,pool,z,values,args.out)
    require(all(sha(q/f)==h for f,h in PINS.items()),"Input drift")


if __name__=="__main__":
    main()
