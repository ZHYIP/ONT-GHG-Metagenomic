#!/usr/bin/env python3
"""
Random share of a large gzipped FASTQ on a server, without room for the file itself.

  sample_remote_fastq.py <url> <bytes> <md5> <share> <out.fastq.gz>

The file comes in ranges, 6 at a time, and is read in order. A read is kept when the crc32 of its id is below share x 2^32: a random
sample that depends neither on the order of the reads nor on the machine. Share 1 keeps all. The md5 is that of the whole file; if it
does not match, or a range cannot be had, nothing is written.
"""
import gzip
import hashlib
import http.client
import os
import sys
import time
import urllib.request
import zlib
from collections import deque
from concurrent.futures import ThreadPoolExecutor

RANGE, AT_ONCE, AHEAD = 32 * 1024 * 1024, 4, 8            # more connections at once and the archive resets them


def fetch(url, a, b, wait=2):
    """Bytes a to b. A cut connection goes on where it broke; 20 tries in a row without one new byte end the run."""
    got, misses = bytearray(), 0
    while len(got) < b - a + 1:
        before = len(got)
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"Range": f"bytes={a + len(got)}-{b}"}), timeout=30) as r:
                while r.status == 206 and (part := r.read1(1 << 20)):        # 200 = the whole file from its start
                    got += part
        except (OSError, http.client.HTTPException):
            pass
        misses = 0 if len(got) > before else misses + 1
        if misses == 20:
            raise SystemExit(f"{url}: bytes {a}-{b} failed")
        if len(got) < b - a + 1:
            time.sleep(min(10, misses + 1) * wait)
    return bytes(got)


def blocks(url, total):
    with ThreadPoolExecutor(AT_ONCE) as pool:
        starts, waiting = iter(range(0, total, RANGE)), deque()
        for a in starts:
            waiting.append(pool.submit(fetch, url, a, min(a + RANGE, total) - 1))
            if len(waiting) == AHEAD:
                yield waiting.popleft().result()
        while waiting:
            yield waiting.popleft().result()


def lines(chunks):
    """Lines of a gzip stream that may have several members (ENA joins files)."""
    z, rest = zlib.decompressobj(31), b""
    for data in chunks:
        while data:
            part = (rest + z.decompress(data)).split(b"\n")
            rest, data = part.pop(), z.unused_data
            yield from part
            if z.eof:
                z = zlib.decompressobj(31)
    if rest:
        yield rest


def main():
    url, total, md5, share, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), sys.argv[5]
    digest, limit, n, kept, bases = hashlib.md5(), share * 2 ** 32, 0, 0, 0

    def seen():
        for data in blocks(url, total):
            digest.update(data)
            yield data
    with gzip.open(out + ".tmp", "wb", compresslevel=1) as o:
        it = lines(seen())
        for head in it:
            seq, plus, qual = next(it), next(it), next(it)
            if head[:1] != b"@" or plus[:1] != b"+" or len(seq) != len(qual):
                sys.exit(f"{url}: read {n + 1} is broken")
            n += 1
            if zlib.crc32(head[1:].split()[0]) < limit:
                kept, bases = kept + 1, bases + len(seq)
                o.write(b"\n".join((head, seq, plus, qual, b"")))
    if digest.hexdigest() != md5:
        os.remove(out + ".tmp")
        sys.exit(f"{url}: md5 {digest.hexdigest()}, expected {md5}")
    os.replace(out + ".tmp", out)
    print(f"{n} reads in the file, {kept} kept, {bases} bases, md5 matches")


if __name__ == "__main__":
    main()
