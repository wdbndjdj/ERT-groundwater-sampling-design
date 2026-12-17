"""Check alternative archive flags for TZ only; never used by build.py.

Use the full DOI archive to recreate m15_TZ.csv. The count, not a released
row-ID crosswalk, can be compared with Lelimouzin et al. (2024), Sect. 2.1.
"""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

from build import BASE, require, table

MEMBERS = {
    3: ("inversion_inputs/R3/HXB_E6_E7_E8_E9_R3_f_LL_Ob_M_15.tx2",
        "27dc3978410bb9433740389cf47527dee7fc1c4348bebceb6d56c07af2016adf"),
    4: ("inversion_inputs/R4/HXB_E6_E7_E8_E9_R4_10gates_f_LL_Ob_M_15.tx2",
        "d6cd00098467a5b3bbf05ad4977313e3f80ac4d759ab4b7409e498f3c7f151ab"),
}


def check_m15(archive, pair_file, out):
    flags = {}
    with (BASE / "inputs.csv").open(encoding="utf-8", newline="") as f:
        primary = {int(row["round"]): row for row in csv.DictReader(f) if row["line"] == "TZ"}
    with ZipFile(archive) as z:
        for r, (member, checksum) in MEMBERS.items():
            left, right = z.read(primary[r]["member"]), z.read(member)
            require(sha256(left).hexdigest() == primary[r]["sha256"], "Unexpected primary member")
            require(sha256(right).hexdigest() == checksum, "Unexpected alternate member")
            a, b = left.splitlines()[1:], right.splitlines()[1:]
            require(len(a) == len(b), "Mismatched line counts")
            for lineno, (u, v) in enumerate(zip(a, b), 2):
                u, v = u.split(), v.split()
                require(u[:23] == v[:23], "ABMN, coordinates, DC readings or Dev differ")
                flags[r, lineno] = int(float(v[23]))
    kept, n = 0, 0
    out.mkdir(parents=True, exist_ok=True)
    with pair_file.open(encoding="utf-8", newline="") as f, table(
            out, "m15_TZ", "q_key R3_tx2_line R4_tx2_line R3_m15_flag R4_m15_flag both_zero") as write:
        for row in csv.DictReader(f):
            if row["contrast"] != "R3_R4" or row["line"] != "TZ":
                continue
            i, j = int(row["tx2_before_line"]), int(row["tx2_after_line"])
            a, b = flags[3, i], flags[4, j]
            keep = int(a == 0 and b == 0)
            write([row["q_key"], i, j, a, b, keep])
            n += 1
            kept += keep
    print(f"TZ R3/R4: {n} shared with manual range flags; {kept} also shared under M_15.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--pairs", type=Path, default=BASE / "pairs.csv")
    parser.add_argument("--out", type=Path, default=BASE)
    args = parser.parse_args()
    check_m15(args.archive, args.pairs, args.out)

