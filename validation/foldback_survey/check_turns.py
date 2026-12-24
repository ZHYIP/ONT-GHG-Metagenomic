#!/usr/bin/env python3
"""
Two checks of the survey's fold-back reads, written after its result (README.md, section 10). They change no rate and no verdict.

  1. Another method: exact 13-mers shared by a read and its own reverse complement, on one anti-diagonal, over an arm of
     325 bp or more (the survey's 650 bp there and back). No aligner. Does it find the same reads?
  2. Other molecules: take the 500 bp in front of the turn of a fold-back read, find other reads that hold them and go on for
     300 bp or more. If those reads run straight on, the genome has no turn there and the fold-back is an artefact. If they
     turn as well, it is a real palindrome.

usage: check_turns.py --runs-table survey_runs.tsv --min-returned 0.01 --out turns.tsv [--part 1/2]
Reads the same first reads of each file as the survey, keeps them in memory only.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import survey_foldback as sf  # noqa: E402

K, WINDOW, MIN_KMERS = 13, 100, 8      # 10 % errors leave 0.9^26 = 6 % of the 13-mers of two arms alike: 8 need about 130 bp
FRONT, BEYOND, NEAR = 500, 300, 200
COLS = ["run", "reads", "foldback", "kmer_mirrored", "both", "only_survey", "only_kmer", "turns_covered", "goes_on", "turns_too",
        "covering_reads_going_on", "covering_reads_turning"]


def kmer_mirror(seq):
    """True if 13-mers of the read and of its reverse complement pair up along one anti-diagonal over an arm of >= 325 bp.

    The arm counts, not the span: a plain read with an adapter at both ends is mirrored over 40 bp, thousands of bp apart.
    """
    b = np.full(256, 4, np.int64)
    b[np.frombuffer(b"ACGT", np.uint8)] = range(4)
    x = b[np.frombuffer(seq.encode(), np.uint8)]
    n = len(x) - K + 1
    if n < 1:
        return False
    fwd, rev, bad = np.zeros(n, np.int64), np.zeros(n, np.int64), np.zeros(n, bool)
    for p in range(K):
        y = x[p:p + n]
        fwd, rev, bad = fwd * 4 + y, rev + (3 - y) * 4 ** p, bad | (y > 3)
    codes, inv, count = np.unique(fwd, return_inverse=True, return_counts=True)
    ok = ~bad & (count[inv] <= 5)                                  # repeated 13-mers say nothing about one turn
    f_at, r_at = np.flatnonzero(ok), np.flatnonzero(~bad)
    order = f_at[np.argsort(fwd[f_at], kind="stable")]
    lo, hi = np.searchsorted(fwd[order], rev[r_at], "left"), np.searchsorted(fwd[order], rev[r_at], "right")
    j = np.repeat(r_at, hi - lo)
    i = order[np.concatenate([np.arange(a, z) for a, z in zip(lo, hi) if z > a])] if len(j) else j
    i, j = i[i < j], j[i < j]
    if len(i) < MIN_KMERS:
        return False
    o = np.argsort(i + j, kind="stable")
    s, i, j = (i + j)[o], i[o], j[o]
    ends = np.searchsorted(s, s + WINDOW, "right")
    a = int(np.argmax(ends - np.arange(len(s))))
    z = ends[a]
    return bool(len(set(i[a:z])) >= MIN_KMERS and i[a:z].max() + K - i[a:z].min() >= sf.MIN_STRETCH // 2)


def check(run, reads):
    """One row for [(name, seq)]: agreement of the two methods, and what other reads do at the turns."""
    import mappy

    def factory(ref):
        return mappy.Aligner(seq=ref, preset="map-ont", extra_flags=sf.FOR_ONLY)

    seqs = [s for _, s in reads]
    hits = [sf.classify(s, factory) for s in seqs]
    fold = [bool(h) and h[0] == "foldback" for h in hits]
    kmer = [kmer_mirror(s) for s in seqs]
    turn = {n: (h[1] - 1 + h[2]) // 2 for n, h in enumerate(hits) if h}
    big = "".join(f">{n}\n{s}\n" for n, s in enumerate(seqs))
    path = f"{run}.{os.getpid()}.tmp.fa"
    with open(path, "w") as fh:
        fh.write(big)
    index = mappy.Aligner(path, preset="map-ont", best_n=50)
    os.unlink(path)
    covered = on = too = n_on = n_too = 0
    for n, yes in enumerate(fold):
        if not yes or turn[n] < FRONT:
            continue
        goes, turns = 0, 0
        seen = set()
        for h in index.map(seqs[n][turn[n] - FRONT:turn[n]]):
            m = int(h.ctg)
            if m == n or m in seen or h.q_en - h.q_st < 0.8 * FRONT or FRONT - h.q_en > 50:
                continue
            at = h.r_en if h.strand > 0 else h.r_st                # where the turn would be in the other read
            beyond = len(seqs[m]) - at if h.strand > 0 else at
            if beyond < BEYOND:
                continue
            seen.add(m)
            if m in turn and abs(turn[m] - at) <= NEAR:
                turns += 1
            else:
                goes += 1
        covered, n_on, n_too = covered + bool(goes or turns), n_on + goes, n_too + turns
        on, too = on + (goes > turns), too + (turns >= goes and turns > 0)
    f, k = np.array(fold), np.array(kmer)
    return [run, len(seqs), int(f.sum()), int(k.sum()), int((f & k).sum()), int((f & ~k).sum()), int((~f & k).sum()),
            covered, on, too, n_on, n_too]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs-table", required=True, help="survey_runs.tsv")
    ap.add_argument("--min-returned", type=float, default=0.01, help="main runs with at least this share of returned bases")
    ap.add_argument("--also", nargs="*", default=[], help="more runs, whatever their share")
    ap.add_argument("--reads", type=int, default=sf.READS)
    ap.add_argument("--part", default="1/1", help="i/n: every n-th run, to share the work")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d = pd.read_csv(a.runs_table, sep="\t")
    d = d[((d["group"] == "main") & (d["returned_share"] >= a.min_returned)) | d["run"].isin(a.also)]
    i, n = map(int, a.part.split("/"))
    rows = []
    for run, url in list(zip(d["run"], d["url"]))[i - 1::n]:
        reads = []
        for name, seq, _ in sf.fastq_records(sf.blocks(url, sf.MAX_MB * 10 ** 6), {}):
            if len(seq) >= sf.MIN_READ:
                reads.append((name, seq))
                if len(reads) == a.reads:
                    break
        rows.append(check(run, reads))
        print(*rows[-1], sep="\t", flush=True)
        pd.DataFrame(rows, columns=COLS).to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
