"""Frozen two-port feedback replay, standard library only. Never writes per-port water values.

Run from any directory: python -I -B .../replay.py --q1 PATH --out NEW_DIR
The output directory must not exist. The require-public-data-to-recompute model is deliberate.
"""
from pathlib import Path
import argparse,csv,hashlib,json,sys
from collections import Counter,defaultdict
from datetime import date,datetime
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from statistics import median
BASE=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(BASE))
from controller import (ONE,CLOCKS,calendar,require,uniform,propagate,ancestor_check,checks)
PROTOCOL="91b1ebda9e044b5b3c216f16de4d331dabdae647da8b47e095f556962c090e18"
PINS={"external_na/derived/water.csv":"ef0b4095a509928d4e4a7a8515b5976e3bb737aa2d53690dfd3666c9fc87d266",
      "sampling/electrical/dates.csv":"c90a641daa23dedb2158852edae71ceeff48dbbf8382c2ca7951ff6931244363",
      "sampling/electrical/geometry.csv":"9f0037527265ac6da5ce470cbfd6f3c823b46cb27bca57ec1246d46aeaef56cc"}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
    with p.open("r",encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))
def save(p,table):
    with p.open("x",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(table[0]),lineterminator="\n")
        w.writeheader();w.writerows(table)
    require(len(rows(p))==len(table),"Table readback")
def pin(q):
    require(sha(BASE/"PROTOCOL.md")==PROTOCOL==(BASE/"PROTOCOL.sha256").read_text().split()[0],"Protocol SHA")
    for key,v in PINS.items():
        require(sha(q/key)==v,"Unrecognized input "+key)
def setup(q):
    geom=rows(q/"sampling/electrical/geometry.csv")
    ports=[v["channel"] for v in geom];z=[float(v["depth_m"]) for v in geom]
    allports=tuple(range(13))
    require(len(ports)==len(set(ports))==13 and z==sorted(z),"Port roster")
    k4=tuple(i for i in allports if z[i] in [10.85,12.77,14.61,16.43])
    require(len(k4)==4,"Prescribed K4")
    days=[]
    for r in rows(q/"sampling/electrical/dates.csv"):
        if r["model"]!="K":continue
        v=[round(float(r[n])*10**8) for n in ports]
        require(tuple(i for i,x in enumerate(v) if x==max(v))==k4,"K maximum changed")
        days.append(date.fromisoformat(r["date"]))
    gaps=[(d-days[i-1]).days for i,d in enumerate(days) if i]
    require(len(days)==15 and Counter(gaps)=={1:10,2:4},"Visit schedule")
    return days,ports,k4,allports

class Archive:
    """Access only the requested port and day. No policy gets the backing table."""
    def __init__(self,q,ports):
        self.ports=ports
        self.record=defaultdict(list)
        with (q/"external_na/derived/water.csv").open(encoding="utf-8-sig",newline="") as f:
            r=csv.reader(f)
            head=next(r)
            self.indices=[head.index(x) for x in ports]
            col=head.index("nominal_datetime")
            for row in r:
                d=datetime.fromisoformat(row[col]).date()
                self.record[d].append(row)
    @lru_cache(None)
    def baseline(self,j):
        col=self.indices[j]
        pre=[F(row[col]) for d,table in self.record.items()
             if date(2002,7,11)<=d<=date(2002,7,15) for row in table if row[col]]
        require(pre,"Calibration missing")
        return median(pre)
    @lru_cache(None)
    def change(self,d,j):
        col=self.indices[j]
        obs=[F(row[col]) for row in self.record[d] if row[col]]
        require(obs,"Missing port-day")
        return median(obs)-self.baseline(j)

def issue(archive,days,ports,clock):
    """A separate callback for each policy and clock. Read exactly its sampled pair."""
    valid=set(combinations(ports,2))
    def pair_only(i,j,pair):
        require(0<=j<i<len(days) and pair in valid,"Unauthorized request")
        visit=days[j]+ONE
        require(visit<days[i] or (clock=="close" and visit==days[i]),"Premature sample")
        if j+1<i:
            pending=days[j+1]+ONE
            require(pending>days[i] or (clock=="strict" and pending==days[i]),"Skipped available visit")
        values=(archive.change(visit,pair[0]),archive.change(visit,pair[1]))
        require((values[0]==values[1])==(round(values[0],8)==round(values[1],8)),"Rank precision discrepancy")
        return values
    return pair_only

def top2(archive,d,ports):
    scores=[round(archive.change(d,p),8) for p in ports]
    best=sum(sorted(scores,reverse=True)[:2])
    return Counter({(a,b):1 for a,b in combinations(ports,2) if scores[a]+scores[b]==best})
def feeds(archive,days,k4,allports):
    policies={};evidence=[];schedule=[]
    for clock in CLOCKS:
        parent=list(calendar(days,clock))
        for i,(d,j) in enumerate(zip(days,parent)):
            schedule.append(dict(clock=clock,index=i+1,decision=d,target=d+ONE,
                gap_days=(d-days[i-1]).days if i else "",ancestor=j+1 if j is not None else "",
                feedback_target=days[j]+ONE if j is not None else "",
                age_days=(d-days[j]-ONE).days if j is not None else ""))
        for n,candidates in ((4,k4),(13,allports)):
            name="feedback"+str(n)
            read_pair=issue(archive,days,candidates,clock)
            laws,state=propagate(days,candidates,clock,read_pair)
            ancestor_check(days,candidates,clock,read_pair,laws)
            policies[clock,name]=laws
            for d,(states,mass,action_count,reads,ties) in zip(days,state):
                evidence.append(dict(clock=clock,policy=name,decision=d,joint_states=states,
                    elementary_mass=mass,action_support=action_count,visited_pair_states=reads,
                    tie_states=ties))
    policies["none","fixed4"]=[uniform(k4) for _ in days]
    policies["none","fixed13"]=[uniform(allports) for _ in days]
    return policies,evidence,schedule

def information_rich(archive,days,allports):
    output={}
    for clock in CLOCKS:
        output[clock,"full_visit13"]=[uniform(allports) if j is None else top2(archive,days[j]+ONE,allports)
                                    for j in calendar(days,clock)]
    output["day_d","full_day13"]=[top2(archive,d,allports) for d in days]
    return output
def digest(policies):
    # A hash commits the probability laws without disclosing per-depth signals.
    packed=[[clock,name,[[[a,b,w] for (a,b),w in sorted(law.items())] for law in laws]]
            for (clock,name),laws in sorted(policies.items())]
    return hashlib.sha256(json.dumps(packed,separators=(",",":")).encode()).hexdigest()
def fmt(q):return format(float(q),".12g")
def evaluate(archive,days,ports,policies):
    daily=[];summary=[];exact=[];items={}
    for (clock,name),laws in policies.items():
        pair_budget=int(not name.startswith("full"))
        totals=Counter()
        for d,dist in zip(days,laws,strict=True):
            value=[max(F(0),archive.change(d+ONE,j)) for j in ports]
            high=max(value)
            den=sum(dist.values())
            util=F(0);equal=0
            for (a,b),n in dist.items():
                require(0<=a<b<13 and n>0,"Invalid pair")
                chosen=max(value[a],value[b])
                util+=n*chosen
                equal+=n*(chosen==high)
            util/=den
            numbers={"oracle":high,"utility":util,"regret":high-util,"equal_best":F(equal,den)}
            require(numbers["regret"]>=0 and 0<=numbers["equal_best"]<=1,"Score bounds")
            vals=dict(clock=clock,policy=name,only_pair_feedback=pair_budget,decision=d,target=d+ONE)
            daily.append(dict(**vals,**{k:fmt(v) for k,v in numbers.items()}))
            items[clock,name,d]=numbers
            for k,v in numbers.items():totals[k]+=v
        means={k:v/len(days) for k,v in totals.items()}
        info=dict(clock=clock,policy=name,only_pair_feedback=pair_budget,visits=len(days),
                  positive_visits=sum(items[clock,name,d]["oracle"]>0 for d in days))
        summary.append(dict(**info,**{k:fmt(v) for k,v in means.items()}))
        exact.append(dict(**info,**{k:str(v) for k,v in means.items()}))
    return daily,summary,exact,items

def crosscheck(q,items,days):
    # Optional independent comparison AFTER all policy laws and scores have been sealed.
    p=q/"sampling/water_score/daily.csv"
    if not p.is_file():return {"performed":False}
    lookup={"K":("none","fixed4"),"uniform":("none","fixed13"),"persistence":("day_d","full_day13")}
    n=0;err=0.
    for r in rows(p):
        if r["variant"]!="primary" or r["model"] not in lookup:continue
        key=(*lookup[r["model"]],date.fromisoformat(r["decision"]))
        err=max(err,max(abs(float(r[k])-float(v)) for k,v in items[key].items()))
        n+=1
    require(n==len(days)*3 and err<1e-9,"Original primary controls")
    return dict(performed=True,row_count=n,max_difference=err,file_sha256=sha(p))

def run(q,dest,compare):
    pin(q)
    require(not dest.exists(),"Use a new output directory")
    days,labels,k4,ports=setup(q)
    tests=checks(days)
    archive=Archive(q,labels)
    partial,ledger,schedule=feeds(archive,days,k4,ports)
    sealed=digest(partial)
    rich=information_rich(archive,days,ports)
    require(digest(partial)==sealed,"Pair law changed")
    both={**partial,**rich}
    all_hash=digest(both)
    daily,summary,exact,items=evaluate(archive,days,ports,both)
    require(digest(both)==all_hash,"Evaluation changed policy")
    require(len(daily)==135 and len(ledger)==60 and len(schedule)==30,"Coverage")
    pin(q)
    dest.mkdir(parents=True,exist_ok=False)
    for filename,table in [("calendar",schedule),("state_counts",ledger),("summary",summary),
                           ("exact_means",exact),("daily",daily)]:
        save(dest/(filename+".csv"),table)
    report=dict(protocol=PROTOCOL,input_sha256=PINS,
        scripts={k:sha(BASE/k) for k in ("controller.py","replay.py")},
        pair_only_law_sha256=sealed,all_laws_sha256=all_hash,tests=tests,
        exact_marginal_matches=60,feedback_policies=4,visits=15,
        files={p.name:sha(p) for p in sorted(dest.glob("*.csv"))})
    path=dest/"checks.json"
    path.write_bytes((json.dumps(report,indent=2,sort_keys=True)+"\n").encode())
    require(json.loads(path.read_bytes())==report,"Readback")
    print((dest/"summary.csv").read_text(encoding="utf-8"))
    print("Checks:",sha(path))
    if compare:
        audit=crosscheck(q,items,days)
        require(audit["performed"],"Need the 07 daily comparison file")
        (dest/"comparison.json").write_bytes((json.dumps(audit,indent=2,sort_keys=True)+"\n").encode())
        print("Original controls:",audit)
if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q1",type=Path,default=BASE.parents[1])
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--compare",action="store_true",help="Compare 07 reference scores only after evaluation")
    args=parser.parse_args()
    run(args.q1.resolve(),args.out.resolve(),args.compare)
