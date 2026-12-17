"""Check the extracted extension package without importing any analysis code."""
import ast
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import stat
import sys


def require(test, message):
    if not test:
        raise ValueError(message)


def files(root, prefix=""):
    for p in sorted(root.iterdir()):
        name = prefix + p.name
        attrs = p.lstat()
        require(not stat.S_ISLNK(attrs.st_mode) and
                not getattr(attrs, "st_file_attributes", 0) & 0x400, "Linked entry: " + name)
        if p.is_dir():
            if p.name != "__pycache__":
                yield from files(p, name + "/")
        else:
            require(p.is_file(), "Not a file: " + name)
            if p.name not in {".DS_Store", "Thumbs.db"}:
                yield name, p


def main():
    root = Path(__file__).resolve().parent
    entries = dict(files(root))
    require("MANIFEST.sha256" in entries, "Missing MANIFEST.sha256")
    manifest = entries.pop("MANIFEST.sha256").read_bytes()
    expected = {}
    for line in manifest.decode("utf-8").splitlines():
        m = re.fullmatch(r"([0-9a-f]{64})  ([A-Za-z0-9_.-]+(?:/[A-Za-z0-9_.-]+)*)", line)
        require(m and not {".", ".."}.intersection(m[2].split("/")), "Malformed manifest")
        require(m[2] not in expected, "Duplicate manifest entry")
        expected[m[2]] = m[1]
    require({"verify.py", "README.md"}.issubset(expected), "Incomplete manifest")
    require(set(entries) == set(expected), "Missing or extra files: " +
            ", ".join(sorted(set(entries) ^ set(expected))))
    scripts = tables = reports = 0
    for name, digest in sorted(expected.items()):
        data = entries[name].read_bytes()
        require(sha256(data).hexdigest() == digest, "SHA-256 mismatch: " + name)
        text = data.decode("utf-8-sig")
        if name.endswith(".py"):
            ast.parse(text, filename=name)
            scripts += 1
        elif name.endswith(".json"):
            require(isinstance(json.loads(text), dict), "Invalid report: " + name)
            reports += 1
        elif name.endswith(".csv"):
            rows = list(csv.reader(io.StringIO(text, newline=""), strict=True))
            require(len(rows) >= 2 and rows[0] and all(len(r) == len(rows[0]) for r in rows),
                    "Invalid table: " + name)
            tables += 1
    print("MANIFEST.sha256", sha256(manifest).hexdigest())
    print(f"PASS: {len(expected)} hashes; {scripts} scripts, {tables} CSV tables, {reports} JSON reports parsed.")
    print("Archive integrity only. No observations accessed or analyses rerun.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, csv.Error, SyntaxError) as exc:
        sys.exit("FAIL: " + str(exc))
