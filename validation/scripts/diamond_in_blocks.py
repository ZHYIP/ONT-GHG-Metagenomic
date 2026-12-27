#!/usr/bin/env python3
"""
Stand-in for `diamond` where one job may not run for long: `blastx` is done on consecutive blocks of reads.

Why   : 5 Gb of reads need about 2.5 hours on 4 CPUs, and DIAMOND writes its output at the very end. Where a job is stopped
        before that, the whole search is lost. Here every finished block is kept.
Use   : put a folder first on PATH that holds this file under the name `diamond`, and name the real program:
          mkdir split && ln -s "$PWD/validation/scripts/diamond_in_blocks.py" split/diamond
          export REAL_DIAMOND="$(command -v diamond)" DIAMOND_BLOCKS="$PWD/blocks" PATH="$PWD/split:$PATH"
        Started again with the same reads, database and options, it goes on at the first missing block.
What  : `diamond blastx -q reads -d db -o out ...` runs with these same arguments on blocks of about 500 Mb (BLOCK_BASES),
        and the outputs are joined in read order. Every other DIAMOND command, and a FASTA query, is passed on unchanged.
Limits: almost the same result as one search, not always the same bytes. On 0.84 Gb of real reads, 1 of 57,993 reads had 6
        hits fewer and no gene count changed (validation/mocks/zymo_hmw_d6322/scored/RESULT.md). DIAMOND picks its algorithm
        by input size, so the run stops when one of several blocks did not use the double-indexed one of a large read set.
The pipeline does not use this file. The public mocks in validation/mocks were searched with it.
"""
import gzip
import hashlib
import os
import subprocess
import sys

REAL = os.environ.get("REAL_DIAMOND", "")
STORE = os.environ.get("DIAMOND_BLOCKS", "diamond_blocks")
BASES = int(os.environ.get("BLOCK_BASES", "500000000"))
WANTED = "Algorithm: Double-indexed"


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 24):
            h.update(chunk)
    return h.hexdigest()


def reads(path):
    """FASTQ records as four lines each; a cut file is an error, not a short read set."""
    p = subprocess.Popen(["gzip", "-cd", path] if path.endswith(".gz") else ["cat", path], stdout=subprocess.PIPE)
    while head := p.stdout.readline():
        yield head, p.stdout.readline(), p.stdout.readline(), p.stdout.readline()
    if p.wait():
        sys.exit(f"diamond_in_blocks: cannot read {path}")


def is_fastq(path):
    with (gzip.open if path.endswith(".gz") else open)(path, "rb") as fh:
        return fh.read(1) == b"@"


def make_plan(path, query):
    """part, first read, last read (1-based). Written once, so that a restart uses the same blocks."""
    rows, first, bases, n = [], 1, 0, 0
    for _, seq, _, _ in reads(query):
        n += 1
        bases += len(seq) - 1
        if bases >= BASES:
            rows.append((first, n))
            first, bases = n + 1, 0
    if first <= n:                       # a small rest joins the block before it: a small input gets another algorithm
        if rows and bases < BASES / 2:
            rows[-1] = (rows[-1][0], n)
        else:
            rows.append((first, n))
    with open(path + ".tmp", "w") as fh:
        fh.writelines(f"{i}\t{a}\t{b}\n" for i, (a, b) in enumerate(rows, 1))
    os.rename(path + ".tmp", path)


def main():
    a = sys.argv[1:]
    if not REAL:
        sys.exit("diamond_in_blocks: set REAL_DIAMOND to the real diamond program")
    if not a or a[0] != "blastx":
        os.execv(REAL, [REAL] + a)
    qi, oi, di = a.index("-q") + 1, a.index("-o") + 1, a.index("-d") + 1
    query, out = a[qi], a[oi]
    if not is_fastq(query):              # not the read set, e.g. the FASTA pieces of the guild step: one plain search
        os.execv(REAL, [REAL] + a)
    db = a[di] if os.path.exists(a[di]) else a[di] + ".dmnd"             # DIAMOND takes the name with or without its suffix
    options = [x for i, x in enumerate(a) if i not in (qi, oi, di)]
    key = hashlib.sha256("\t".join(options + [md5(query), md5(db)]).encode()).hexdigest()[:16]
    folder = os.path.join(STORE, key)
    os.makedirs(folder, exist_ok=True)
    plan = os.path.join(folder, "plan.tsv")
    if not os.path.exists(plan):
        make_plan(plan, query)
    with open(plan) as fh:
        parts = [tuple(map(int, line.split())) for line in fh]
    if parts and (parts[0][1] != 1 or any(p[2] + 1 != q[1] for p, q in zip(parts, parts[1:]))):
        sys.exit(f"diamond_in_blocks: {plan} has a gap")

    def tsv(i):
        return os.path.join(folder, f"part_{i}.tsv")

    done = [i for i, *_ in parts if os.path.exists(tsv(i))]
    print(f"{len(parts)} blocks in {folder}, done: {done}", file=sys.stderr, flush=True)
    records, n = reads(query), 0
    for i, first, last in parts:
        todo = not os.path.exists(tsv(i))
        fastq, log = os.path.join(folder, f"part_{i}.fastq"), os.path.join(folder, f"part_{i}.log")
        fh = open(fastq, "wb") if todo else None
        while n < last:
            record = next(records)
            n += 1
            if todo:
                fh.writelines(record)
        if not todo:
            continue
        fh.close()
        b = list(a)
        b[qi], b[oi] = fastq, tsv(i) + ".tmp"
        with open(log, "w") as lf:
            subprocess.run([REAL] + b, check=True, stdout=lf, stderr=lf)
        with open(log, errors="replace") as lf:
            if len(parts) > 1 and WANTED not in lf.read():
                sys.exit(f"diamond_in_blocks: block {i} did not use the double-indexed algorithm of a whole search: {log}")
        os.rename(tsv(i) + ".tmp", tsv(i))
        os.unlink(fastq)
        print(f"block {i} done (reads {first} to {last})", file=sys.stderr, flush=True)
    if next(records, None) is not None:
        sys.exit("diamond_in_blocks: reads beyond the plan")
    with open(out, "wb") as o:
        for i, *_ in parts:
            with open(tsv(i), "rb") as p:
                while chunk := p.read(1 << 24):
                    o.write(chunk)


if __name__ == "__main__":
    main()
