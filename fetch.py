# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

"""Acquire only missing upstream files. Never execute downloaded code here."""
import argparse
import csv
import hashlib
import gzip
import io
from pathlib import Path
import tarfile
from urllib.request import urlopen

root = Path(__file__).resolve().parent
cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--cache", type=Path, help="Local directory containing original source downloads")
args = cli.parse_args()
geo = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
xcell = "https://raw.githubusercontent.com/dviraran/xCell/20e2919eefd37e15af35f29f4944e30697098a28/"
with (root / "inputs.tsv").open(encoding="utf8") as file:
    rows = [r for r in csv.DictReader(file, delimiter="\t") if r["role"] == "external"]

def obtain(url, name):
    print(name, flush=True)
    if args.cache:
        return (args.cache / name).read_bytes()
    with urlopen(url, timeout=300) as response:
        return response.read()

def verify(content, r):
    if hashlib.sha256(content).hexdigest() != r["SHA256"]:
        raise ValueError("Unexpected content, check upstream version: " + r["path"])

archive = None
for r in rows:
    file = root / "data" / r["path"]
    if file.exists():
        verify(file.read_bytes(), r)
        continue
    name, series = file.name, r["series"]
    prefix = geo + series[:-3] + "nnn/" + series + "/"
    if name == "GSE106602_SpainRIF_rawcounts.csv":
        source = "GSE106602_raw_counts_GRCh38.p13_NCBI.tsv.gz"
        counts = obtain("https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE106602&format=file&type=rnaseq_counts&file="+source, source)
        if hashlib.sha256(counts).hexdigest() != "2d0dede59bc214f5e4d1397468ffcc192972de982d32ed77f5ac776ccd39cd92":
            raise ValueError(source)
        table = csv.reader(io.StringIO(gzip.decompress(counts).decode()), delimiter="\t")
        header = next(table)
        with (file.parent / "metadata_LH7.csv").open(encoding="utf-8-sig") as h:
            samples = [v[0] for v in list(csv.reader(h))[1:]]
        ix = [header.index(s) for s in samples]
        result = io.StringIO(newline="")
        writer = csv.writer(result, delimiter=";")
        writer.writerow(["Symbol", *samples])
        with (file.parent / "LH7_symbols.tsv").open(encoding="utf8") as h:
            for entry, gene in zip(table, csv.DictReader(h,delimiter="\t"),strict=True):
                if entry[0]!=gene["GeneID"]:
                    raise ValueError("Gene mapping mismatch")
                writer.writerow([gene["Symbol"], *(entry[i] for i in ix)])
        blob = result.getvalue().encode("utf-8-sig")
    elif name.startswith("xCell"):
        blob = obtain(xcell + ("R/" if name.endswith(".R") else "data/") + name, name)
    elif name.endswith("_NCBI.tsv.gz"):
        blob = obtain("https://www.ncbi.nlm.nih.gov/geo/download/?acc=" + series +
                      "&format=file&type=rnaseq_counts&file=" + name, name)
    elif series == "GSE305811":
        if archive is None:
            tar = obtain(prefix+"suppl/GSE305811_RAW.tar", "GSE305811_RAW.tar")
            archive = tarfile.open(fileobj=io.BytesIO(tar),mode="r:")
        item = archive.getmember(name)
        if not item.isfile() or item.size != int(r["bytes"]):
            raise ValueError(name)
        blob = archive.extractfile(item).read()
    else:
        blob = obtain(prefix + ("matrix/" if "_series_matrix" in name else "suppl/") + name, name)
    verify(blob, r)
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_bytes(blob)
print(len(rows), "external files verified.")
