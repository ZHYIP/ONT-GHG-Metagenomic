#!/usr/bin/env python3
"""first_reads.py <run> <bases> <out.fastq.gz>: the first reads of a run's first FASTQ file at ENA, until <bases> are reached."""
import csv
import gzip
import os
import subprocess
import sys
import time
import zlib
from concurrent.futures import ThreadPoolExecutor

run, want, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
api = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=fastq_ftp,fastq_bytes&format=tsv"
row = next(csv.DictReader(subprocess.run(["curl", "-fsSL", "--retry", "5", api], capture_output=True, text=True, check=True).stdout.splitlines(),
                          delimiter="\t"))
url, size, C = "https://" + row["fastq_ftp"].split(";")[0], int(row["fastq_bytes"].split(";")[0]), 16 << 20


def part(i):
    a, b = i * C, min((i + 1) * C, size) - 1
    kept = f"{out}.part{i}"                       # a finished block is kept, so a stopped download goes on
    if os.path.exists(kept) and os.path.getsize(kept) == b - a + 1:
        return open(kept, "rb").read()
    for _ in range(40):
        r = subprocess.run(["curl", "-fsS", "--max-time", "300", "-r", f"{a}-{b}", url], capture_output=True).stdout
        if len(r) == b - a + 1:
            with open(kept, "wb") as fh:
                fh.write(r)
            return r
        time.sleep(15)
    sys.exit(f"{url}: bytes from {a} do not arrive")


z, rest, bases, reads, i, n = zlib.decompressobj(31), b"", 0, 0, 0, (size + C - 1) // C
with gzip.open(out + ".tmp", "wb", compresslevel=1) as o, ThreadPoolExecutor(6) as ex:
    while bases < want and i < n:
        for data in ex.map(part, range(i, min(i + 6, n))):
            while data:
                rest += z.decompress(data)
                data = z.unused_data
                if z.eof:
                    z = zlib.decompressobj(31)
            lines = rest.split(b"\n")
            k = (len(lines) - 1) // 4 * 4
            for j in range(0, k, 4):
                if bases < want:
                    o.write(b"\n".join(lines[j:j + 4]) + b"\n")
                    bases, reads = bases + len(lines[j + 1]), reads + 1
            rest = b"\n".join(lines[k:])
        i += 6
os.rename(out + ".tmp", out)
for k in range(n):
    if os.path.exists(f"{out}.part{k}"):
        os.remove(f"{out}.part{k}")
print(f"{url}: {reads} reads, {bases} bases")
