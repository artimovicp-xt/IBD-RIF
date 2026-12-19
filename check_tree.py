# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

"""Dependency-free checkout test. This does not substitute for run.py."""
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

if not __debug__:
    sys.exit("Run without -O: verification uses assertions.")

root = Path(__file__).resolve().parent
tracked = subprocess.check_output(
    ["git", "ls-files", "-z"], cwd=root
).decode().strip("\0").split("\0")
paths = set(tracked)
with (root / "inputs.tsv").open(encoding="utf-8") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
external = {"data/" + r["path"] for r in rows if r["role"]=="external"}
declared = {"data/" + r["path"] for r in rows} - external
assert declared == {s for s in paths if s.startswith("data/")}
assert len(declared) + len(external) == len(rows)
assert not external.intersection(paths)
assert len(external) == 37 and len(declared) == 77
assert not any(s.startswith((".r-lib/", ".venv/", "data/out/")) for s in paths)
for row in rows:
    if row["role"]=="external":
        continue
    file = root / "data" / row["path"]
    assert file.stat().st_size == int(row["bytes"]), file
    with file.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == row["SHA256"], file
for name in paths:
    p = root / name
    assert p.stat().st_size < 100 * 1024**2, p
    assert not name.startswith("data/out/") and p.suffix.lower() not in {
        ".zip", ".log", ".pyc", ".rhistory", ".rdata", ".env", ".rds", ".rda", ".gz", ".tar"
    }, name
    if p.suffix in (".R", ".py"):
        text = p.read_text(encoding="utf-8")
        assert not re.search(r"(?i)(?:\b[a-z]:[\\/]|/(?:Users|home|mnt|Volumes)/)", text), name
        if p.suffix == ".py":
            compile(text, name, "exec")
lock = json.loads((root / "renv.lock").read_text())
with (root / "R-packages.tsv").open() as f:
    pins = dict(list(csv.reader(f, delimiter="\t"))[1:])
assert all(pins[k] == v["Version"] for k, v in lock["Packages"].items())
assert set(pins) - set(lock["Packages"]) == set(
    "compiler graphics grDevices grid methods parallel splines stats stats4 tools utils".split()
)
print(len(declared), "verified data files.", len(external), "external inputs.", len(paths), "tracked files. R pins agree.")
