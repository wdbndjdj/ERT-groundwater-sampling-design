"""Optional: make a byte-preserving TX2 subset of the exact Zenodo payload.

No network access. The original was published at DOI 10.5281/zenodo.7014792.
Usage: python prepare_subset.py /path/to/inversion_inputs.zip --out selected_tx2.zip
The selected members, not the ZIP envelope, are compared by SHA-256.
"""
import argparse
import csv
import hashlib
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

BASE = Path(__file__).resolve().parent
ARCHIVE_SHA256 = "61a06086fae2a9dbf20d5b937caec674eddc1f5cd20627d49906981b651656a5"


def make_subset(source, destination):
    with source.open("rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    if digest.hexdigest() != ARCHIVE_SHA256:
        raise ValueError("Wrong source ZIP; check the exact DOI version before continuing.")
    with (BASE / "inputs.csv").open(encoding="utf-8", newline="") as f:
        members = list(csv.DictReader(f))
    if len(members) != 21 or len({m["member"] for m in members}) != 21:
        raise ValueError("Expected 21 distinct TX2 inputs.")
    if source.resolve() == destination.resolve():
        raise ValueError("Refusing to overwrite source.")
    with ZipFile(source) as full, ZipFile(destination, "x") as part:
        for m in members:
            data = full.read(m["member"])
            if hashlib.sha256(data).hexdigest() != m["sha256"]:
                raise ValueError(f"Member checksum mismatch: {m['member']}")
            info = ZipInfo(m["member"], (2022, 8, 22, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            part.writestr(info, data, compress_type=ZIP_DEFLATED, compresslevel=6)
    with ZipFile(destination) as z:
        if z.testzip() is not None or len(z.infolist()) != len(members):
            raise ValueError("Invalid subset ZIP.")
    print(f"Verified {len(members)} unmodified member bodies in {destination.resolve()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--out", type=Path, default=BASE / "selected_tx2.zip")
    args = parser.parse_args()
    make_subset(args.source, args.out)

