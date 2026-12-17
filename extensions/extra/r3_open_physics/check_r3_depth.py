"""Compare two vertical orders of Cape Cod R3 volumes with signed ER data.

Python 3.10+, standard library only. Pass the directory of the three original
ZIPs. Aggregate CSV goes to stdout; no input is extracted or modified.
"""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
from itertools import combinations
import math
from pathlib import Path
from statistics import mean, median
import struct
import sys
from zipfile import ZipFile


ARCHIVES = {
    "geometry.zip": "a23b25619de964e72ebbe95359b1d8048117ac86223a5f57721f75b3394c217c",
    "ER_data_files.zip": "b5a6713828c0cd1260477d5ce76086fd439d93ba9d19cd09bd6b88387b1d8bab",
    "R3_inversions.zip": "f87370e1abd4b21dff9fcb5d849b815df484ce0cb6a899dbbad98ff4d9ab980d",
}
COMPARISONS = (
    ("020627", "background0627-0628"),
    ("020715", "background0711-0715"),
    ("020720_1", "3Dbatch_20July_1"),
)
DEPTHS = tuple(7.5 + 3 * i for i in range(8))


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def workbook(blob):
    """Read the regular-sector Workbook stream of these checked OLE2 files."""
    def u32(data, pos):
        return struct.unpack_from("<I", data, pos)[0]

    def sector(i):
        check(0 <= i < len(blob) // 512 - 1, "Invalid sector")
        return blob[512 * (i+1):512 * (i+2)]

    check(blob[:8] == bytes.fromhex("D0CF11E0A1B11AE1") and blob[30:32] == b"\x09\x00", "OLE2 header")
    nfat = u32(blob, 44)
    check(nfat <= 109, "Unexpected file allocation table")
    fat = []
    for i in range(nfat):
        fat.extend(struct.unpack("<128I", sector(u32(blob, 76 + 4*i))))

    def chain(i):
        seen = set()
        while i != 0xFFFFFFFE:
            check(i not in seen, "Cyclic sector chain")
            seen.add(i)
            yield sector(i)
            i = fat[i]

    directory = b"".join(chain(u32(blob, 48)))
    for i in range(0, len(directory), 128):
        if directory[i:i+18] == "Workbook\0".encode("utf-16le"):
            size = u32(directory, i+120)
            check(size >= 4096, "Expected regular sectors")
            return b"".join(chain(u32(directory, i+116)))[:size]
    raise ValueError("Missing Workbook stream")


def er_rows(blob):
    """Only numeric BIFF8 MULRK and NUMBER data cells in the first sheet."""
    wb = workbook(blob)

    def records(pos):
        while pos + 4 <= len(wb):
            kind, n = struct.unpack_from("<HH", wb, pos)
            if kind == 0x000A:  # EOF
                break
            yield kind, wb[pos+4:pos+4+n]
            pos += 4+n

    def rk(v):
        if v & 2:
            x = (v if v < 2**31 else v - 2**32) >> 2
        else:
            x = struct.unpack("<d", struct.pack("<II", 0, v & 0xFFFFFFFC))[0]
        return x / 100 if v & 1 else x

    sheet = next(struct.unpack_from("<I", data)[0] for kind, data in records(0) if kind == 0x0085)
    rows = {}
    for kind, data in records(sheet):
        if kind == 0x00BD:  # MULRK: row index, flags, ABMN, sometimes resistance
            r, first = struct.unpack_from("<HH", data)
            last = struct.unpack_from("<H", data, len(data)-2)[0]
            check(first == 0 and last in (8, 9) and r not in rows, "MULRK layout")
            rows[r] = [rk(struct.unpack_from("<I", data, 6+6*c)[0]) for c in range(last+1)]
        elif kind == 0x0203:  # NUMBER: uncompressed signed resistance in J
            r, c = struct.unpack_from("<HH", data)
            check(c == 9 and len(rows[r]) == 9, "NUMBER layout")
            rows[r].append(struct.unpack_from("<d", data, 6)[0])
    check(set(rows) == set(range(1, 7201)), "Unexpected ER rows")
    for r in range(1, 7201):
        row = rows[r]
        check(len(row) == 10 and row[1:9:2] == [1]*4, "ER columns")
        yield tuple(int(x) for x in row[2:9:2]), row[9]


def geometry(archive):
    def lines(name, skip):
        return [s for s in archive.read(name).decode("ascii").splitlines()[skip:] if s.strip()]

    xyz = {}
    for s in lines("elecposi.txt", 2):
        k, x, y, z = map(int, s.split())
        xyz[k] = x, y, z
    sites = sorted({p[:2] for p in xyz.values()})
    rows = [r.split("\t") for r in lines("nodeloc.txt", 1)]
    nodes = [[float(r[i]) for r in rows if r[i].strip()] for i in range(3)]
    check(len(xyz) == 96 and len(sites) == 4 and list(map(len, nodes)) == [51, 43, 72], "Geometry")
    return xyz, sites, nodes


def apparent_profile(blob, xyz, sites):
    def h(i, j):
        x, y, z = xyz[j]
        return (1 / math.dist(xyz[i], xyz[j]) + 1 / math.dist(xyz[i], (x, y, -z))) / (4 * math.pi)

    grouped = defaultdict(list)
    for (a, b, m, n), resistance in er_rows(blob):
        near = [(xyz[i][:2], (xyz[i][2]+xyz[j][2])/2) for i in (a, b) for j in (m, n)
                if xyz[i][:2] == xyz[j][:2] and abs(xyz[i][2] - xyz[j][2]) == 1]
        if len(near) != 2 or near[0][0] == near[1][0] or near[0][1] != near[1][1]:
            continue
        g = h(a, m) - h(a, n) - h(b, m) + h(b, n)
        check(resistance * g > 0, "Unexpected polarity; no rows are sign-filtered")
        holes = tuple(sorted(w for w, _ in near))
        key = tuple(sorted((tuple(sorted((a, b))), tuple(sorted((m, n))))))
        grouped[near[0][1], holes, key].append(resistance / g)
    configs = {(d, holes): mean(v) for (d, holes, _), v in grouped.items()}
    hole_pairs = list(combinations(sites, 2))
    check(len(grouped) == len(configs) == 48, "Expected one unique configuration per depth and hole pair")
    return [mean(configs[d, p] for p in hole_pairs) for d in DEPTHS]


def image_profile(data, sites, nodes, reverse):
    x, y, z = nodes
    def local(site, d):
        i, j = x.index(site[0]), y.index(site[1])
        layer = range(z.index(d - 0.5), z.index(d + 0.5))
        check(len(layer) == 2, "Expected two vertical cells")
        return mean(data[(a*42+b)*71 + (70-k if reverse else k)]
                    for a in (i-1, i) for b in (j-1, j) for k in layer)
    return [mean(local(site, d) for site in sites) for d in DEPTHS]


def main(folder):
    for name, digest in ARCHIVES.items():
        check(sha256((folder / name).read_bytes()).hexdigest() == digest, "Archive SHA-256 mismatch: " + name)
    with ZipFile(folder / "geometry.zip") as geo:
        xyz, sites, nodes = geometry(geo)
    results = []
    with ZipFile(folder / "ER_data_files.zip") as er, ZipFile(folder / "R3_inversions.zip") as r3:
        for image, survey in COMPARISONS:
            observed = apparent_profile(er.read("ER_data_files/" + survey + ".xls"), xyz, sites)
            data = list(map(float, r3.read("R3_inversions/" + image + ".res").split()))
            check(len(data) == 50*42*71 and min(data) > 0, "Unexpected R3 array")
            for reverse in (False, True):
                proxy = image_profile(data, sites, nodes, reverse)
                errors = [abs(math.log(p / a)) for p, a in zip(proxy, observed)]
                results.append((image, "reversed" if reverse else "increasing",
                                f"{median(errors):.6f}", f"{median(errors[1:]):.6f}"))
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("image", "depth_order", "median_abs_ln_ratio_8", "median_abs_ln_ratio_without_7.5m"))
    out.writerows(results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("zip_directory", type=Path)
    main(parser.parse_args().zip_directory)
