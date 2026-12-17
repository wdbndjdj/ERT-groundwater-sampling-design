"""One-loss thought experiment after endpoint replay; no new decisions.

python -I -B -S loss_check.py --q1 Q1_PATH --results DIRECTORY
Reads the private rational daily table. Creates only an aggregate loss.json.
"""
from pathlib import Path
import argparse
from fractions import Fraction as F
import sys
BASE = Path(__file__).resolve().parent
sys.path.insert(0,str(BASE))
from replay import PAIRS, MODELS, ONE, pin, freeze, digest, observe, read, require, sha, avg, dump

DAILY = "c2290fa531dc8139134ae4851277b89d0d9b3614b489b3a3f61e0f38f5a2d18a"
LAW = "5e4f6fdeef0175737c81ef46217586415eeae1f480d2b14a70a514e8c603ce10"


def mix(q, a, b):
    return (1-q)*a+q*b


def run(root, results):
    pin(root)
    days, ports, _, actions = freeze(root)
    require(digest(days,actions) == LAW and sha(results/"daily.csv") == DAILY, "Record changed")
    table = {(r["decision"],r["model"]):r for r in read(results/"daily.csv")}
    require(len(table) == len(days)*len(MODELS), "Not the original date-policy matrix")
    def value(d,m,field):
        r = table[str(d),m]
        require(r["target"] == str(d+ONE), "Not calendar day +1")
        return F(r[field])
    def line(d,m,q,field):
        return mix(q,value(d,m,"max_"+field),value(d,m,"mean_"+field))
    def loss(m,q):
        return avg(line(d,m,q,"regret") for d in days)
    def contrast(q):
        return loss("persistence",q)-loss("upper",q)
    a, b = contrast(F(0)), contrast(F(1))
    require(a < 0 < b, "No interior crossing")
    q0 = -a/(b-a)
    require(contrast(q0) == 0 and contrast(q0/2)<0<contrast((1+q0)/2), "Crossing")
    require(all(line(d,"Z",q,"regret") == line(d,"upper",q,"regret")
                for q in (0,1) for d in days), "Z is not daily equivalent")
    x = observe(root,days,ports,actions)
    cases = (F(0),q0/2,q0,(1+q0)/2,F(1))
    for d in days:
        # Evaluate each originally selected pair before loss is realized.
        for q in cases:
            u = {}
            for i,j in PAIRS:
                both = max(x[d][i],x[d][j])
                u[i,j] = (1-q)*both + (q/2)*x[d][i] + (q/2)*x[d][j]
            oracle = max(u.values())
            for m in MODELS:
                got = avg(u[p] for p in actions[d,m])
                require(oracle == line(d,m,q,"oracle") and got == line(d,m,q,"utility")
                        and oracle-got == line(d,m,q,"regret"), "Weighted endpoint disagreement")
    res = dict(contrast="mean shortfall: persistence minus static upper (also Z)",
               units="microSiemens per centimetre", intercept=str(a), slope=str(b-a),
               at_one=str(b), q_star=str(q0), q_star_decimal=float(q0),
               equal_shortfall=str(loss("upper",q0)), equal_shortfall_decimal=float(loss("upper",q0)),
               lower_shortfall_below="persistence", lower_shortfall_above="upper and Z",
               checked_q=[str(q) for q in cases], date_pair_checks=len(days)*len(PAIRS)*len(cases),
               date_policy_checks=len(days)*len(MODELS)*len(cases), daily_Z_upper_equal=True,
               exact=True, daily_sha256=DAILY, actions_sha256=LAW, note_sha256=sha(BASE/"LOSS_NOTE.md"))
    dump(results/"loss.json",res)
    print(res)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--q1",type=Path,default=BASE.parents[1])
    p.add_argument("--results",type=Path,required=True)
    arg = p.parse_args()
    run(arg.q1.resolve(),arg.results.resolve())
