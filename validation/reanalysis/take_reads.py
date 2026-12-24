#!/usr/bin/env python3
"""
First N reads of a gzipped FASTQ at ENA, as FASTA, without downloading the rest.

The file is read as a stream and the connection is closed after N complete records; a broken connection goes on at the
byte it stopped (Accept-Ranges). A stream that ends inside a record, or inside the gzip data, gives the complete records
before that place. Reads are named r1, r2, ... by their place in the file.

Outputs: --out FASTA (gzip), --info one line: run, reads, bases, bytes_read, file_bytes, first_name, last_name
"""
import argparse
import gzip
import http.client
import os
import re
import sys
import time
import urllib.request
import zlib


def fastq_records(chunks):
    """(name, sequence) of each complete record in gzip bytes that may stop anywhere; joined gzip members are fine."""
    d, tail, rec = zlib.decompressobj(31), b"", []
    for c in chunks:
        while c:
            text = d.decompress(c)
            c = b""
            if d.eof:
                c, d = d.unused_data, zlib.decompressobj(31)
            lines = (tail + text).split(b"\n")
            tail = lines.pop()
            for ln in lines:
                rec.append(ln.rstrip(b"\r"))
                if len(rec) == 4:
                    name, seq, plus, qual = rec
                    if name[:1] != b"@" or plus[:1] != b"+" or len(seq) != len(qual):
                        raise ValueError(f"not a FASTQ record: {name[:80]!r}")
                    yield name[1:].decode(), seq.decode()
                    rec = []


def stream(url, size, chunk=1 << 20, tries=30, wait=10):
    """The bytes of a file from its start, going on where a broken connection stopped. Gives up after `tries` connections
    in a row without a byte."""
    pos, failed = 0, 0
    while pos < size:
        before, why = pos, "no data"
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={pos}-"})
            with urllib.request.urlopen(req, timeout=60) as r:
                m = re.search(r"bytes (\d+)-\d+/(\d+)", r.headers.get("Content-Range", ""))
                if r.status != 206 or not m or int(m[1]) != pos or int(m[2]) != size:
                    sys.exit(f"{url}: ENA answers {r.status} {r.headers.get('Content-Range')}, expected {size} bytes")
                while b := r.read(chunk):
                    pos += len(b)
                    yield b
        except (OSError, http.client.HTTPException) as e:
            why = e
        failed = 0 if pos > before else failed + 1
        if failed == tries:
            sys.exit(f"{url}: {tries} tries without data at byte {pos}: {why}")
        if pos < size:
            time.sleep(min(wait * (failed + 1), 60))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--url", required=True)
    ap.add_argument("--bytes", type=int, required=True, help="size of the file in studies.tsv")
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--info", required=True)
    a = ap.parse_args()
    seen = [0]

    def counted():
        for b in stream(a.url, a.bytes):
            seen[0] += len(b)
            yield b

    n = bases = 0
    first = name = ""
    with gzip.open(a.out + ".tmp", "wt", compresslevel=1) as fo:
        for name, seq in fastq_records(counted()):
            n, bases, first = n + 1, bases + len(seq), first or name
            fo.write(f">r{n}\n{seq}\n")
            if n == a.n:
                break
    if n < a.n:
        sys.exit(f"{a.run}: only {n} reads in the file, {a.n} wanted")
    os.replace(a.out + ".tmp", a.out)
    with open(a.info, "w") as fo:
        fo.write("run\treads\tbases\tbytes_read\tfile_bytes\tfirst_name\tlast_name\n"
                 f"{a.run}\t{n}\t{bases}\t{seen[0]}\t{a.bytes}\t{first}\t{name}\n")


if __name__ == "__main__":
    main()
