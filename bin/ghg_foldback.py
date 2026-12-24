#!/usr/bin/env python3
"""
Find fold-back reads among reads with DIAMOND hits on both strands (R38).

A fold-back read is one molecule read there and back: a stretch of it is followed by its own
reverse complement, so a gene copy in that stretch shows once on each strand but is one copy.
A read holding two real copies of a gene in opposite orientation (an inverted pair) also shows
the gene on both strands, but there each copy is a different stretch of the read.

Test: align each candidate read to its own reverse complement (minimap2 via mappy, preset
map-ont, forward strand only, so the trivial self-match is excluded). An alignment of
read[qs:qe] to rc(read)[rs:re] says that read[qs:qe] is the reverse complement of
read[L-re:L-rs]. If that partner stretch is the same stretch (they overlap by >= 50% of the
shorter one), the stretch is its own mirror: a fold-back, reported as pal_start..pal_end
(1-based, inclusive, the union of the two). An inverted pair maps onto the other copy
(overlap ~0); a read with no reverse-complement alignment is not a fold-back.

The overlap is ~1 for a fold-back and ~0 for an inverted pair with a spacer, so the 50% cut is
not fitted to data. Limit: minimap2 bridges a short spacer, so two inverted copies less than
~500 bp apart look like a fold-back and count once (a lost copy). On simulated reads with 4% errors
and copies 80-100% identical, pairs were flagged at spacers <= 300 bp, about half at 400 bp and
never at >= 500 bp. A fold-back whose return half is too noisy to align is missed, and both its
halves then count (a false call, not a lost copy); on simulated reads it was still found with 18%
errors on the return half.

Second question, for the copies per Gb (R45): how many bases of the sample were read twice? The gene count
leaves out the second copy of a fold-back read, so the bases of its second half must leave the denominator
too. A random sample of all reads is tested, not only those with hits. For this a fold-back must also pass
the rules of validation/foldback_survey, which keep out natural palindromes and tandem repeats: a mirrored
stretch of >= 650 bp and >= 10% of the read, no more than 200 bp from a read end, and not a short repeat.
Half of the stretch is returned bases.

Input
  --hits     one sample's DIAMOND hits (outfmt 6: qseqid sseqid pident length qstart qend ...)
  --reads    that sample's reads (FASTQ/FASTA, gzipped or not); only candidates are read, via seqkit
Output
  --out      TSV: sample, read_id, read_len, foldback, pal_start, pal_end (one row per candidate)
  --share-out  TSV: sample, reads_tested, bases_tested, foldback_reads, returned_bases, returned_share
"""
import argparse
import heapq
import os
import subprocess
import sys
import tempfile
import zlib

import pandas as pd

FOR_ONLY = 0x100000          # minimap2 MM_F_FOR_ONLY: align to the forward strand of the target only
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
MIN_STRETCH, MIN_SHARE, END_GAP, MIN_DISTINCT = 650, 0.10, 200, 0.5      # as in validation/foldback_survey
SHARE_COLS = ["sample", "reads_tested", "bases_tested", "foldback_reads", "returned_bases", "returned_share"]
COLS = ["sample", "read_id", "read_len", "foldback", "pal_start", "pal_end"]


def rc(s):
    return s.translate(COMP)[::-1]


def candidates(hits_path):
    """Reads with at least one hit on each strand (DIAMOND minus-strand hits have qstart > qend)."""
    if os.path.getsize(hits_path) == 0:
        return []
    h = pd.read_csv(hits_path, sep="\t", header=None, usecols=[0, 4, 5], names=["read", "qs", "qe"],
                    dtype={"read": str})
    minus = h["qe"] < h["qs"]
    both = set(h.loc[minus, "read"]) & set(h.loc[~minus, "read"])
    return sorted(both)


def read_seqs(path):
    """Minimal FASTA/FASTQ reader for the small candidate file written by seqkit."""
    seqs, name, buf, fastq = {}, None, [], None
    with open(path) as fh:
        lines = iter(fh)
        for line in lines:
            line = line.rstrip("\n")
            if fastq is None and line:
                fastq = line.startswith("@")
            if fastq and line.startswith("@"):
                name = line[1:].split()[0]
                seqs[name] = next(lines).strip()
                next(lines)
                next(lines)
            elif not fastq and line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif not fastq:
                buf.append(line.strip())
    if not fastq and name is not None:
        seqs[name] = "".join(buf)
    return seqs


def self_rc_segment(seq, aligner_factory):
    """(foldback, pal_start, pal_end): the read's longest stretch that is its own reverse complement."""
    L = len(seq)
    best = None
    for h in aligner_factory(rc(seq)).map(seq):
        qs, qe, ms, me = h.q_st, h.q_en, L - h.r_en, L - h.r_st   # partner stretch, in read coordinates
        ov = max(0, min(qe, me) - max(qs, ms)) / max(1, min(qe - qs, me - ms))
        if ov >= 0.5:
            lo, hi = min(qs, ms), max(qe, me)
            if best is None or hi - lo > best[1] - best[0]:
                best = (lo, hi)
    if best is None:
        return 0, "", ""
    return 1, best[0] + 1, best[1]


def returned_bases(seq, aligner_factory):
    """Bases of the read that repeat, backwards, what it had already read."""
    hit, a, b = self_rc_segment(seq, aligner_factory)
    size = b - a + 1 if hit else 0
    if size < max(MIN_STRETCH, MIN_SHARE * len(seq)) or min(a - 1, len(seq) - b) > END_GAP:
        return 0
    half = seq[a - 1:a - 1 + size // 2][:4000]
    n = len(half) - 7
    return size // 2 if len({half[i:i + 8] for i in range(n)}) >= MIN_DISTINCT * n else 0      # else a tandem repeat


def sample_reads(path, k, threads):
    """k reads with the smallest hash of their id: a random sample that does not depend on the order of the file."""
    heap = []
    p = subprocess.Popen(["seqkit", "fx2tab", "-i", "-j", str(threads), path], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        rid, seq = line.split("\t", 2)[:2]
        key = (-zlib.crc32(rid.encode()), rid)
        if len(heap) < k:
            heapq.heappush(heap, (key, seq.rstrip("\n")))
        elif key > heap[0][0]:
            heapq.heapreplace(heap, (key, seq.rstrip("\n")))
    if p.wait():
        sys.exit(f"ghg_foldback: seqkit could not read {path}")
    return [seq for _, seq in heap]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", required=True)
    ap.add_argument("--reads", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=1, help="threads for seqkit")
    ap.add_argument("--share-out", help="write the share of bases read twice")
    ap.add_argument("--share-reads", type=int, default=20000, help="reads to test for it; 0 = none, the share is then 0")
    a = ap.parse_args()

    def factory(ref):
        import mappy
        return mappy.Aligner(seq=ref, preset="map-ont", extra_flags=FOR_ONLY)

    ids = candidates(a.hits)
    rows = []
    if ids:
        with tempfile.TemporaryDirectory() as tmp:
            idf, cand = os.path.join(tmp, "ids.txt"), os.path.join(tmp, "cand.fx")
            with open(idf, "w") as fh:
                fh.write("\n".join(ids) + "\n")
            subprocess.run(["seqkit", "grep", "-j", str(a.threads), "-f", idf, a.reads, "-o", cand], check=True)
            seqs = read_seqs(cand)
        missing = [i for i in ids if i not in seqs]
        if missing:
            sys.exit(f"ghg_foldback: {len(missing)} candidate reads not found in {a.reads}, e.g. {missing[0]}")
        for rid in ids:
            fb, ps, pe = self_rc_segment(seqs[rid], factory)
            rows.append((a.sample, rid, len(seqs[rid]), fb, ps, pe))
    pd.DataFrame(rows, columns=COLS).to_csv(a.out, sep="\t", index=False)
    n_fb = sum(r[3] for r in rows)
    print(f"{a.sample}: {len(rows)} reads with hits on both strands, {n_fb} fold-back", file=sys.stderr)
    if a.share_out:
        seqs = sample_reads(a.reads, a.share_reads, a.threads) if a.share_reads > 0 else []
        back = [returned_bases(s, factory) for s in seqs]
        bases = sum(map(len, seqs))
        row = (a.sample, len(seqs), bases, sum(x > 0 for x in back), sum(back), sum(back) / bases if bases else 0.0)
        pd.DataFrame([row], columns=SHARE_COLS).to_csv(a.share_out, sep="\t", index=False)
        print(f"{a.sample}: {100 * row[-1]:.2f}% of the bases of {len(seqs)} reads were read twice", file=sys.stderr)


if __name__ == "__main__":
    main()
