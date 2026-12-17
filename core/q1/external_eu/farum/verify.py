"""Check local release members. Does not write or execute files or contact the network."""
import csv
import hashlib
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent


def main():
    n = 0
    for line in (HERE / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split("  ", 1)
        if Path(name).name != name or name in {".", ".."}:
            raise ValueError("Untrusted verification path")
        path = HERE / name
        if path.is_symlink() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("Unexpected or changed release file: " + name)
        n += 1
    with (HERE / "inputs.csv").open(encoding="utf-8", newline="") as f:
        members = {m["member"]: m["sha256"] for m in csv.DictReader(f)}
    with ZipFile(HERE / "selected_tx2.zip") as z:
        if len(z.infolist()) != 21 or set(z.namelist()) != set(members):
            raise ValueError("Unexpected archive member list")
        for name, digest in members.items():
            if hashlib.sha256(z.read(name)).hexdigest() != digest:
                raise ValueError("Changed TX2 member: " + name)
    print(f"Verified {n} release files and {len(members)} exact Zenodo TX2 member bodies.")


if __name__ == "__main__":
    main()

