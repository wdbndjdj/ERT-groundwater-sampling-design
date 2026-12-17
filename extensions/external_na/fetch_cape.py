"""Fetch the Cape Cod F626 data directly from the public HydroShare record.

The default is the minimum required subset. No authentication or credentials.
Source files are governed by CC BY-NC 4.0. Do not redistribute as code.
"""
from argparse import ArgumentParser
from hashlib import sha256, md5
from pathlib import Path
from urllib.request import urlopen
import json
import os
import tempfile

ROOT = Path(__file__).resolve().parent
UID = "d2481d34e4414494a24a0be0f14bd3a1"
DOI = "10.4211/hs."+UID
API = "https://www.hydroshare.org/hsapi/resource/"+UID+"/"
CONTENTS = "https://www.hydroshare.org/resource/"+UID+"/data/contents/"
# Pinned against the immutable record and its own byte sizes and MD5 digests.
FILES = {
    "geometry.zip": (8160, "2c52caac07aaefb784e43c4bf872d32b", "a23b25619de964e72ebbe95359b1d8048117ac86223a5f57721f75b3394c217c"),
    "ER_data_files.zip": (7393405, "fbca7e2431f974b70c30053dbe6a28af", "b5a6713828c0cd1260477d5ce76086fd439d93ba9d19cd09bd6b88387b1d8bab"),
    "MLSdata2002.xls": (242176, "5314d74d2864866a6efda099f7c5c6ed", "5eda3afd0fa636ae81dbb04bec9a469ebfc635b5beb573ad344b03c2edd9bb8f"),
    "R3_inversions.zip": (12298986, "804335ff41cb64fa2867e2ab5c4a46c8", "f87370e1abd4b21dff9fcb5d849b815df484ce0cb6a899dbbad98ff4d9ab980d"),
}
REQUIRED = tuple(k for k in FILES if not k.startswith("R3_"))


def validate(name, buf):
    size, md, sha = FILES[name]
    if len(buf) != size or sha256(buf).hexdigest() != sha or md5(buf, usedforsecurity=False).hexdigest() != md:
        raise ValueError(f"Size or checksum mismatch for {name}")


def checked_read(path):
    path = Path(path)
    if path.stat().st_size != FILES[path.name][0]:
        raise ValueError(f"Unexpected size for {path.name}")
    data = path.read_bytes()
    validate(path.name, data)
    return data


def fetch(dest, include_inversions=False):
    dest = Path(dest)
    dest.mkdir(exist_ok=True, parents=True)
    with urlopen(API+"files/?format=json", timeout=60) as src:
        manifest = json.loads(src.read(2000000))
    metadata = {x["file_name"]: x for x in manifest["results"]}
    for name in (FILES if include_inversions else REQUIRED):
        size, md, sha = FILES[name]
        if metadata[name]["checksum"] != md or metadata[name]["size"] != size:
            raise ValueError(f"Upstream checks changed: {name}")
        path = dest/name
        if path.exists():
            checked_read(path)
            print("Verified existing", name, size, sha)
            continue
        with urlopen(CONTENTS+name, timeout=120) as src:
            data = src.read(size+1)
        validate(name, data)
        with tempfile.NamedTemporaryFile(dir=dest, delete=False) as handle:
            handle.write(data)
        os.replace(handle.name, path)
        checked_read(path)
        print("Downloaded and verified", name, size, sha)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path, default=ROOT/"raw")
    p.add_argument("--include-inversions", action="store_true", help="Also fetch the optional R3 archive for the conditional analysis")
    opts = p.parse_args()
    print(f"Kamini Singha (2019), HydroShare, https://doi.org/{DOI} [CC BY-NC 4.0]")
    fetch(opts.raw, opts.include_inversions)
