"""USDA / Ag Data Commons 28849928 v1: byte-verified acquisition and lossless indexing.

Python 3.10+ standard library. Run `python ertio.py --offline` to rebuild the tables
from the original files. No inversion, row removal or noise weighting occurs here.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import csv
from datetime import datetime
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
from statistics import median
from tempfile import NamedTemporaryFile
import time
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parent
RAW, OUT = ROOT / "data/raw", ROOT / "data/derived"
META = RAW / "article_v1.json"
API = "https://api.figshare.com/v2/articles/28849928/versions/1"
DOI = "10.15482/USDA.ADC/28849928.v1"
# Hash the complete immutable file roster, not the mutable citation/preview metadata.
ROSTER_SHA = "b716ced0d5ffd89c16f41f5eeadfb9b0db3a3a385aaa7068fb103b0237d40733"
CORE = {"3D Timelapse Electrical Resistivity Imaging", "Hydrological Data", "Tracer data"}
GEOM = "ERI Electrode position.csv"
NOMINAL = "electrode_loc_fanned.csv"
EPOCHS = tuple(f"t{i:02d}" for i in range(1, 16))
T0 = datetime(2022, 6, 20, 16, 14)
FIELDS = ("epoch,row_id,a,b,m,n,timestamp,elapsed_min,time_setting,regime,pair_key,"
          "direction,polarity,n_same,n_reverse,vp_mv,in_ma,r_ohm,r_canonical_ohm,"
          "k_m,rhoa_ohm_m,rho_export,dev_export,sp_export,ip_export,spa5,spa6,spa7,"
          "spa8,flags").split(",")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def roster(data):
    meta = json.loads(data)
    require(meta["doi"] == DOI and meta["version"] == 1 and meta["license"]["name"] == "CC0",
            "Unexpected article, version or license")
    files = sorted((f["id"], f["name"], f["size"], f["computed_md5"],
                    meta["folder_structure"][str(f["id"])]) for f in meta["files"])
    payload = json.dumps(files, ensure_ascii=False, separators=(",", ":")).encode()
    require(hashlib.sha256(payload).hexdigest() == ROSTER_SHA, "File roster differs from v1")
    for f in meta["files"]:
        require(f["computed_md5"] == f["supplied_md5"], f"Source MD5 disagreement: {f['id']}")
        require(f["download_url"] == "https://ndownloader.figshare.com/files/" + str(f["id"]),
                f"Unknown download address for {f['id']}")
    return meta


def verify(path, f):
    md5, sha = hashlib.md5(usedforsecurity=False), hashlib.sha256()
    require(path.stat().st_size == f["size"], f"Unexpected file size: {path.name}")
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            md5.update(chunk)
            sha.update(chunk)
    require(md5.hexdigest() == f["computed_md5"], f"MD5 mismatch: {path.name}")
    return sha.hexdigest()


def retrieve(url, dest, validate, offline):
    # Existing raw bytes are never silently replaced, even if their hash fails.
    if dest.exists():
        return validate(dest)
    if offline:
        raise FileNotFoundError(f"Offline mode, missing {dest}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(5):
        tmp = None
        try:
            req = Request(url, headers={"User-Agent": "USDA-ERT-replication/1.0"})
            with urlopen(req, timeout=90) as stream, NamedTemporaryFile(
                    dir=dest.parent, suffix=".part", delete=False) as out:
                tmp = Path(out.name)
                for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                    out.write(chunk)
            result = validate(tmp)
            tmp.replace(dest)
            return result
        except Exception as exc:
            if attempt == 4:
                raise RuntimeError(f"Download failed: {url}: {exc}") from exc
            time.sleep(1 + attempt)
        finally:
            if tmp:
                tmp.unlink(missing_ok=True)


@contextmanager
def output_csv(name, header):
    with NamedTemporaryFile(dir=OUT, mode="w", encoding="utf-8", newline="",
                            suffix=".tmp", delete=False) as fp:
        path = Path(fp.name)
        try:
            writer = csv.writer(fp, lineterminator="\n")
            writer.writerow(header)
            yield writer
        except BaseException:
            fp.close()
            path.unlink(missing_ok=True)
            raise
    path.replace(OUT / name)


def acquire(scope, offline, workers):
    meta = retrieve(API, META, lambda p: roster(p.read_bytes()), offline)
    items = []
    for f in sorted(meta["files"], key=lambda f: f["id"]):
        folder = meta["folder_structure"][str(f["id"])]
        # Keep the original basename. Non-core supplementary material can share names.
        path = RAW / f["name"] if folder in CORE else RAW / "supplement" / folder / f["name"]
        items.append((f, folder, path, folder in CORE or scope == "all"))
    chosen = [x for x in items if x[3]]
    require(len(chosen) == (28 if scope == "core" else 366), "Incomplete source inventory")
    require(len({x[2] for x in items}) == len(items), "Local path collision")

    def fetch(entry):
        f, _, path, _ = entry
        return f["id"], retrieve(f["download_url"], path, lambda p: verify(p, f), offline)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        hashes = dict(pool.map(fetch, chosen))
    with output_csv("source_manifest.csv", [
            "file_id", "source_folder", "source_name", "download_url", "bytes", "source_md5",
            "sha256", "selected", "relative_path", "doi", "license", "license_url"]) as wr:
        for f, folder, path, selected in items:
            wr.writerow([f["id"], folder, f["name"], f["download_url"], f["size"],
                         f["computed_md5"], hashes.get(f["id"], ""), int(selected),
                         path.relative_to(ROOT).as_posix(), DOI, meta["license"]["name"],
                         meta["license"]["url"]])
    print(f"{DOI}: {len(hashes)}/366 files verified, {sum(f['size'] for f, *_ in chosen)} bytes; CC0")


def read_csv(name):
    # The archive contains CRCRLF endings. Ignore blank physical lines only.
    with (RAW / name).open("r", encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f)
        header = [x.strip() for x in next(rows)]
        require(len(set(header) - {""}) == sum(bool(k) for k in header), f"Duplicate fields: {name}")
        for row in rows:
            if not row:
                continue
            require(len(row) == len(header), f"{name}: malformed row {rows.line_num}")
            require(all(k or not v for k, v in zip(header, row)), f"{name}: unnamed data")
            yield {k: v.strip() for k, v in zip(header, row) if k}


def coords(name):
    vals = [tuple(float(row[k]) for k in row) for row in read_csv(name)]
    require(len(set(vals)) == len(vals) == 96 and all(len(v) == 3 and v[2] == 0 for v in vals),
            f"{name}: need 96 distinct flat-surface electrodes")
    return dict(enumerate(vals, start=1))


def electrodes():
    positions = coords(GEOM)
    e0 = min(e for e, _, _ in positions.values())
    n0 = min(n for _, n, _ in positions.values())
    with output_csv("electrodes.csv", [
            "electrode_id", "x_m", "y_m", "z_m", "easting_m", "northing_m", "line_id", "line_slot"]) as wr:
        for i, (e, n, z) in positions.items():
            wr.writerow([i, f"{e-e0:.3f}", f"{n-n0:.3f}", z, e, n, (i-1)//16+1, (i-1)%16+1])
    return positions


def geometry(positions, quad):
    a, b, m, n = (positions[i] for i in quad)
    g = (1 / math.dist(a, m) - 1 / math.dist(a, n)
         - 1 / math.dist(b, m) + 1 / math.dist(b, n)) / (2 * math.pi)
    return 1 / g if abs(g) > 1e-14 else None


def pair(quad):
    a, b, m, n = quad
    p, q = sorted((a, b)), sorted((m, n))
    sign = (1 if a < b else -1) * (1 if m < n else -1)
    key = "|".join(f"{i}-{j}" for i, j in sorted([p, q]))
    return key, ("F" if p < q else "R"), sign


@lru_cache(maxsize=None)
def timestamp(value):
    if not value:
        return "", ""
    # t05 rows 3713..3715: a date alone, bounded by 23:59 and an explicit 00:00.
    if value == "6/21/2022":
        value += " 0:00"
    dt = datetime.strptime(value, "%m/%d/%Y %H:%M")
    return dt.isoformat(timespec="minutes"), int((dt - T0).total_seconds() / 60)


def quad_of(row):
    return tuple(int(row[f"Spa.{i}"]) for i in (1, 2, 3, 4))


def fmt(x):
    return "" if x is None else format(x, ".15g")


def regime(t):
    return "S" + t if t else "UNKNOWN"


def export_audit(geom):
    """Compare candidate export conventions; do not rescale or optimize the measurements."""
    labels = ("survey", "nominal", "line_1", "line_0p01", "snake_0p01")
    with output_csv("export_geometry_diagnostic.csv", [
            "epoch", "stratum", "n_source", "n_comparable", *labels]) as wr:
        for epoch in EPOCHS:
            groups = {name: Counter() for name in ("all", "within_line", "cross_line")}
            for rec in read_csv(epoch + ".csv"):
                q = quad_of(rec)
                v, i, rho = (float(rec[k]) for k in ("Vp", "In", "Rho"))
                within = len({(x-1)//16 for x in q}) == 1
                parts = (groups["all"], groups["within_line" if within else "cross_line"])
                for count in parts:
                    count["n"] += 1
                if not v or not i or not rho:
                    continue
                k, k_nom, k_line, k_snake = geom[q]
                factors = (k, k_nom, k_line, k_line / 100 if k_line is not None else None, k_snake)
                for count in parts:
                    count["comparable"] += 1
                for label, factor in zip(labels, factors):
                    if factor is None:
                        continue
                    # Conservative envelope for rounded exports, not instrument noise.
                    tol = .005 * abs(i) + .0005 * (abs(rho) + abs(factor)) + .005 * .0005
                    if abs(rho * i - factor * v) <= tol:
                        for count in parts:
                            count[label] += 1
            for name, counts in groups.items():
                wr.writerow([epoch, name, counts["n"], counts["comparable"],
                             *(counts[label] for label in labels)])


def convert(positions):
    quads = [quad_of(row) for row in read_csv("t01.csv")]
    require(len(quads) == 5174 and all(len(set(q)) == 4 and set(q) <= positions.keys()
                                      for q in quads), "Invalid t01 sequence")
    pair_info = [pair(q) for q in quads]
    counts = Counter((key, d) for key, d, _ in pair_info)
    keys = sorted({k for k, _ in counts})
    nominal = coords(NOMINAL)
    linear = {i: (i, 0) for i in positions}
    # Falsification controls for Rho only: not survey positions or inversion grids.
    snake = {i: ((15 - j if line % 2 else j) / 100, line / 100)
             for i in positions for line, j in [divmod(i-1, 16)]}
    geom = {q: tuple(geometry(points, q) for points in (positions, nominal, linear, snake))
            for q in set(quads)}
    export_audit(geom)
    with output_csv("pair_inventory.csv", ["pair_key", "n_f", "n_r", "pair_class"]) as pairs:
        for key in keys:
            fwd, rev = counts[key, "F"], counts[key, "R"]
            label = "one_way" if not fwd * rev else ("one_each" if fwd == rev == 1 else "multiple")
            pairs.writerow([key, fwd, rev, label])
    with output_csv("observations.csv", FIELDS) as obs, output_csv("epochs.csv", [
            "epoch", "period", "n_rows", "start_clock", "end_clock", "regime_counts",
            "zero_current", "negative_current", "abs_current_lt_1", "zero_voltage",
            "dev_nonzero", "n_signed", "agree_survey", "agree_nominal", "median_abs_R_ohm",
            "median_rhoa_ohm_m", "export_comparable", "export_fit_survey", "export_fit_line",
            "export_fit_snake"]) as epochs:
        for epoch in EPOCHS:
            records = list(read_csv(epoch + ".csv"))
            require([quad_of(x) for x in records] == quads, f"{epoch}: ABMN sequence changed")
            by_regime, qc = Counter(), Counter()
            vals, rho_values, times = [], [], []
            for rid, (row, q, info) in enumerate(zip(records, quads, pair_info), 1):
                key, d, polarity = info
                n_same, n_rev = counts[key, d], counts[key, "F" if d == "R" else "R"]
                when, elapsed = timestamp(row.get("Date"))
                t = row.get("Time", "")
                by_regime[regime(t)] += 1
                if when:
                    times.append(when)
                vp, current, exported = (float(row[k]) for k in ["Vp", "In", "Rho"])
                k, k_nom, k_line, k_snake = geom[q]
                r = vp / current if current else None
                rho = r * k if r is not None and k is not None else None
                flags = []
                for condition, name in [
                        (not current, "zero_current"), (current < 0, "negative_current"),
                        (abs(current) < 1, "abs_current_lt_1"), (not vp, "zero_voltage"),
                        (not when, "missing_clock"), (not t, "missing_setting"),
                        (row.get("Date") == "6/21/2022", "midnight_inferred"),
                        (not n_rev, "one_way"), (n_same > 1 or n_rev > 1, "multiple"),
                        (k is None, "undefined_k"), (rho is not None and rho < 0, "negative_rhoa")]:
                    if condition:
                        flags.append(name)
                        qc[name] += 1
                qc["dev_nonzero"] += float(row["Dev."]) != 0
                if r is not None:
                    vals.append(abs(r))
                    if rho is not None:
                        rho_values.append(rho)
                if r:
                    qc["n_signed"] += 1
                    qc["agree_survey"] += k is not None and k * r > 0
                    qc["agree_nominal"] += k_nom is not None and k_nom * r > 0
                    if exported:
                        qc["export_comparable"] += 1
                        for label, factor in [("survey", k), ("line", k_line), ("snake", k_snake)]:
                            qc["export_fit_" + label] += (
                                factor is not None and abs(r * factor - exported) <= .01 * abs(exported))
                obs.writerow([epoch, rid, *q, when, elapsed, t, regime(t), key, d, polarity,
                              n_same, n_rev, row["Vp"], row["In"], fmt(r),
                              fmt(None if r is None else r * polarity), fmt(k), fmt(rho),
                              row["Rho"], row["Dev."], row["Sp"], row.get("M", ""),
                              *(row.get("Spa." + str(i), "") for i in range(5, 9)), ";".join(flags)])
            require(times == sorted(times) and len(times) in (0, len(records)),
                    f"{epoch}: non-monotone or incomplete time stamps")
            period = "undated" if not times else ("june_event" if times[0].startswith("2022-06") else "other")
            epochs.writerow([epoch, period, len(records), min(times, default=""), max(times, default=""),
                             ";".join(f"{k}:{v}" for k, v in by_regime.items()),
                             *(qc[k] for k in ("zero_current", "negative_current", "abs_current_lt_1",
                                               "zero_voltage", "dev_nonzero", "n_signed",
                                               "agree_survey", "agree_nominal")),
                             fmt(median(vals)), fmt(median(rho_values)),
                             *(qc[k] for k in ("export_comparable", "export_fit_survey",
                                               "export_fit_line", "export_fit_snake"))])
    return len(quads), len(keys)


def check(n, key_count):
    # Reopen outputs; detect shifted raw fields, dropped rows and altered ABMN signs.
    with (OUT / "observations.csv").open(encoding="utf-8", newline="") as f:
        rows = csv.DictReader(f)
        require(rows.fieldnames == FIELDS, "Header mismatch")
        for epoch in EPOCHS:
            total = 0
            for total, raw in enumerate(read_csv(epoch + ".csv"), 1):
                row = next(rows)
                require(row["epoch"] == epoch and int(row["row_id"]) == total and
                        tuple(int(row[k]) for k in "abmn") == quad_of(raw) and
                        row["time_setting"] == raw.get("Time", "") and
                        row["timestamp"] == timestamp(raw.get("Date"))[0], "Row mismatch")
                current = float(raw["In"])
                if current:
                    require(math.isclose(float(row["r_ohm"]) * current, float(raw["Vp"]),
                                         rel_tol=1e-12, abs_tol=1e-12), "Transfer resistance mismatch")
                else:
                    require(not row["r_ohm"] and "zero_current" in row["flags"], "Zero-current leak")
            require(total == n, f"Partial epoch {epoch}")
        require(next(rows, None) is None, "Extra observations")
    for name, expected in [("pair_inventory", key_count), ("epochs", len(EPOCHS)),
                           ("export_geometry_diagnostic", 3 * len(EPOCHS)),
                           ("electrodes", 96), ("source_manifest", 366)]:
        with (OUT / (name + ".csv")).open(encoding="utf-8", newline="") as f:
            require(sum(1 for _ in csv.DictReader(f)) == expected, name + ": row count mismatch")
    print(f"Verified {len(EPOCHS)} x {n} = {len(EPOCHS)*n} rows; {key_count} pair keys per epoch.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="Read local files only; never contact the API")
    parser.add_argument("--scope", choices=("core", "all"), default="core",
                        help="core: 28 files; all: 366 files incl. unrelated supplements (~692 MB)")
    parser.add_argument("--workers", type=int, choices=range(1, 17), default=6, metavar="1..16")
    args = parser.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    acquire(args.scope, args.offline, args.workers)
    check(*convert(electrodes()))


if __name__ == "__main__":
    main()
