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

Input
  --hits     one sample's DIAMOND hits (outfmt 6: qseqid sseqid pident length qstart qend ...)
  --reads    that sample's reads (FASTQ/FASTA, gzipped or not); only candidates are read, via seqkit
Output
  --out      TSV: sample, read_id, read_len, foldback, pal_start, pal_end (one row per candidate)
"""
import argparse
import os
import subprocess
import sys
import tempfile

import pandas as pd

FOR_ONLY = 0x100000          # minimap2 MM_F_FOR_ONLY: align to the forward strand of the target only
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", required=True)
    ap.add_argument("--reads", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=1, help="threads for seqkit grep")
    a = ap.parse_args()

    ids = candidates(a.hits)
    rows = []
    if ids:
        import mappy

        def factory(ref):
            return mappy.Aligner(seq=ref, preset="map-ont", extra_flags=FOR_ONLY)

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


if __name__ == "__main__":
    main()
