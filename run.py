# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

"""Replay the manuscript analyses. Run from any working directory."""
import argparse
import csv
import hashlib
from importlib.metadata import version
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = DATA / "out"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--check", action="store_true", help="Check software and data only")
parser.add_argument("--rscript", default=shutil.which("Rscript"))
parser.add_argument("--r-library", type=Path, help="Isolate contributed R packages here")
parser.add_argument("--verify", action="store_true", help="Recheck an existing run, without refitting")
args = parser.parse_args()
if not __debug__ or not args.rscript:
    sys.exit("Run Python without -O and supply --rscript if Rscript is not on PATH.")
env = os.environ.copy()
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    env[key] = "1"
if args.r_library:
    lib = args.r_library.resolve(strict=True)
    env.update(R_LIBS_USER=str(lib), R_LIBS_SITE=str(lib), R_LIBS=str(lib))

def step(script, *params):
    cmd = ([args.rscript, "--vanilla"] if script.endswith(".R")
           else [sys.executable, "-E", "-s", "-X", "utf8"])
    print("Running", script, *params, flush=True)
    subprocess.run([*cmd, ROOT / "src" / script, *params], cwd=DATA, env=env, check=True)

def check():
    if sys.version_info[:2] != (3, 12):
        sys.exit("Use Python 3.12")
    for line in (ROOT / "requirements.txt").read_text().splitlines():
        name, pin = line.split("==")
        if version(name) != pin:
            sys.exit("Expected " + line)
    with (ROOT / "inputs.tsv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    files = {p.relative_to(DATA).as_posix() for p in DATA.rglob("*")
             if p.is_file() and OUT not in p.parents}
    if files != {r["path"] for r in rows} or len(files) != len(rows):
        sys.exit("Input inventory mismatch")
    for row in rows:
        with (DATA / row["path"]).open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != row["SHA256"]:
                sys.exit("Checksum mismatch: " + row["path"])
    print(len(rows), "verified inputs and references")
    step("check.R")

check()
if args.check:
    sys.exit()
if not args.verify:
    OUT.mkdir(exist_ok=False)
    step("xcell.R")
    for contrast in ("RIF_vs_fertile", "CD_vs_UC", "CD_vs_Control", "UC_vs_Control"):
        step("de.R", contrast)
    for script in ("external.R", "bench.py", "final_prior.py", "fisher.R",
                   "verify.py", "ml.py", "audit.py", "contrasts.py", "models.py",
                   "validate_models.py", "candidate.R", "figure.R", "pathways.R"):
        step(script)
for script in ("qc.py", "reconcile.py", "compare.py"):
    step(script)
print("All numerical checks passed.")
