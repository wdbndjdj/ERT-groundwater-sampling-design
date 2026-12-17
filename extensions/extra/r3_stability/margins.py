"""Protocol 19, primary margins only. See README.md for the four frozen inputs."""
import csv
from decimal import Decimal as D, localcontext, ROUND_HALF_EVEN
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys
from zipfile import ZipFile

DEPTHS = "7.26 9.09 10.85 12.77 14.61 16.43 18.28 20.12 21.94 23.78 25.61 27.46 29.23"
K = [int(D(s)*2) for s in DEPTHS.split()]  # containing cells on the verified 0.5-m core
QUANTUM = D("1e-8")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def audit(zipfile, actions, summary, daily):
    check(sha256(zipfile.read_bytes()).hexdigest() ==
          "f87370e1abd4b21dff9fcb5d849b815df484ce0cb6a899dbbad98ff4d9ab980d", "ZIP checksum")
    dates = json.loads(actions.read_text(encoding="utf-8-sig"))["date"]
    check(len(dates) == 15 and sum(r["n"] for r in dates) == 30, "locked dates/files")
    records, worst = [], D(0)
    with ZipFile(zipfile) as z:
        def block(name):
            nonlocal worst
            values = z.read(name).split()
            check(len(values) == 149100, "non-full R3 model")
            data = [[D(values[71*(42*i+j)+k].decode("ascii")) for k in K]
                    for i, j in product((24, 25), (20, 21))]
            for line in data:
                for v in line:
                    half = D("0.5").scaleb(v.as_tuple().exponent)
                    worst = max(worst, half/v)
            return data

        ref = block("R3_inversions/020715.res")
        last = None
        for rec in dates:
            prefix = "R3_inversions/" + rec["day"].replace("-", "")[2:]
            files = [block(n) for n in sorted(z.namelist()) if n.startswith(prefix)
                     and n.endswith(".res") and "notop" not in n]
            check(len(files) == rec["n"], rec["day"] + " image count")
            v = [sum(100*(r[p]/a[p]).ln() for f in files for r, a in zip(ref, f))
                 / (4*len(files)) for p in range(13)]
            q = [s.quantize(QUANTUM, rounding=ROUND_HALF_EVEN) for s in v]
            rank = sorted(range(13), key=q.__getitem__, reverse=True)
            i, j, k = rank[:3]
            pair = sorted((i, j))
            check(q[j] > q[k] and [pair] == rec["actions"], rec["day"] + " frozen choice")
            check(rank[:3] == sorted(range(13), key=v.__getitem__, reverse=True)[:3],
                  "rounding changed the first three ranks")
            gap = v[j] - v[k]
            records.append(dict(decision=rec["day"], target=rec["target"], first=i, second=j,
                                third=k, switch=int(last is not None and pair != last),
                                gap_100ln=f"{gap:.12f}", rounded_gap_100ln=f"{q[j]-q[k]:.8f}",
                                gap_in_quanta=f"{gap/QUANTUM:.2f}",
                                ratio_contrast_pct=f"{100*((gap/100).exp()-1):.6f}"))
            last = pair

    # Optional deterministic bound, not a measurement-error model. Four log terms
    # per two-score difference; averaging cannot increase a uniform absolute bound.
    source_bound = -400*(1-worst).ln()
    check(source_bound < D("0.006141") and min(D(r["gap_100ln"]) for r in records)
          > source_bound + QUANTUM, "display-rounding bound")

    # Only after locking the ranks, join two already-scored policies for the five
    # specified targets. R3 equals 'shallow' there, not generally on all 15 dates.
    losses = {}
    for row in rows(daily):
        if row["model"] in {"shallow", "Z"}:
            num, _, den = row["max_regret"].partition("/")
            losses[row["decision"], row["target"], row["model"]] = D(num)/D(den or "1")
    gaps = []
    for r in records:
        focus = "2002-07-20" <= r["target"] <= "2002-07-24"
        ar = zloss = delta = ""
        if focus:
            check(sorted([r["first"], r["second"]]) == [0, 1], "not the shallow pair")
            ar, zloss = (losses[r["decision"], r["target"], m] for m in ("shallow", "Z"))
            delta = ar-zloss
            gaps.append(delta)
        r.update(R3_uS_cm=ar, Z_uS_cm=zloss, R3_minus_Z_uS_cm=delta)
    s, = (r for r in rows(summary) if r["setting"] == "date")
    check(len(gaps) == 5 and sum(gaps) == D("1238.5") and
          D(s["archive"])-D(s["Z"]) == D("76.4"), "locked shortfalls")
    out = csv.DictWriter(sys.stdout, fieldnames=list(records[0]), lineterminator="\n")
    out.writeheader()
    out.writerows(records)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("Usage: python margins.py R3_inversions.zip archive_actions.json archive_summary.csv daily.csv")
    with localcontext() as ctx:
        ctx.prec = 45
        audit(*map(Path, sys.argv[1:]))
