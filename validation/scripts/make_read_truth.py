#!/usr/bin/env python3
"""
Build read-level gene truth using the pipeline's counting unit:
a read is a true observation of gene g when it covers >= --min-gene-cov of g.

Modes
  badread : simulated reads; source coordinates parsed from Badread read headers
            (e.g. "NC_000913.3,+strand,12345-23456"; chimeras carry several segments,
            each scored separately; junk/random reads carry no segment and get no truth).
            Needs --reference (the FASTA given to badread simulate). The interval s-e of a
            '-strand' read is on the reverse complement in Badread < 0.6.0 (forward [L-e, L-s))
            and on the forward strand from 0.6.0 on, and the header does not say which. The
            reads do: --minus-coords auto compares '-strand' reads with the reference at both
            places and stops if they do not agree on one. An interval running past the end of a
            circular contig wraps to its start.
  paf     : real reads (e.g. the D6331 mock) mapped with `minimap2 -c -x map-ont`;
            primary alignments with MAPQ >= --min-mapq only

Gene table (TSV with header): contig, start, end, gene  [+ optional clade, genome]
  1-based inclusive coordinates of every confirmed target-gene copy
  (built by placement-based annotation, see validation/README.md)

Each gene copy counts at most once per read (a fold-back read aligns twice to one locus but is one molecule).

With --origins (badread mode) the places the reads come from are also written as PAF lines, MAPQ 60 and identity as
Badread states it, so that mock_report.py works on simulated reads without aligning them.

Output TSV: sample, read_id, gene, contig, gene_start, gene_end, covered_frac
"""
import argparse
import bisect
import gzip
import re
import sys
from collections import defaultdict

SEG = re.compile(r"([^\s,]+),([+-])strand,(\d+)-(\d+)")
COMPLEMENT = str.maketrans("ACGTacgt", "TGCATGCA")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def load_genes(path):
    by_contig = defaultdict(list)
    with opener(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for col in ("contig", "start", "end", "gene"):
            if col not in idx:
                sys.exit(f"gene table missing column '{col}'")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            by_contig[p[idx["contig"]]].append(
                (int(p[idx["start"]]), int(p[idx["end"]]), p[idx["gene"]]))
    index = {}
    for contig, genes in by_contig.items():
        genes.sort()
        starts = [g[0] for g in genes]
        max_len = max(g[1] - g[0] + 1 for g in genes)
        index[contig] = (starts, genes, max_len)
    return index


def hits(index, contig, r_start, r_end, min_cov):
    """Genes on contig covered >= min_cov by the 1-based read interval."""
    if contig not in index:
        return
    starts, genes, max_len = index[contig]
    i = bisect.bisect_right(starts, r_end)
    while i > 0:
        i -= 1
        g_start, g_end, gene = genes[i]
        if g_end < r_start - max_len:
            break
        ov = min(g_end, r_end) - max(g_start, r_start) + 1
        frac = ov / (g_end - g_start + 1)
        if frac >= min_cov:
            yield gene, g_start, g_end, frac


def load_reference(paths):
    contigs = {}
    for path in paths:
        name = None
        with opener(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    contigs[name] = []
                elif name is not None:
                    contigs[name].append(line.strip().upper())
    return {name: "".join(parts) for name, parts in contigs.items()}


def minus_coords(path, contigs, n_reads=200, k=15, min_len=500, min_agree=0.95):
    """'forward' or 'reverse': the strand on which this file counts '-strand' intervals, read off the bases.

    Each of the first n_reads usable '-strand' reads votes for the place that shares more k-mers with it.
    """
    votes, minus_reads = {"forward": 0, "reverse": 0}, 0
    with opener(path) as fh:
        for header in fh:
            seq = next(fh).strip()
            next(fh), next(fh)
            segs = SEG.findall(header)
            minus_reads += any(strand == "-" for _, strand, _, _ in segs)
            if len(segs) != 1 or segs[0][1] != "-" or segs[0][0] not in contigs:
                continue
            ref, s, e = contigs[segs[0][0]], int(segs[0][2]), int(segs[0][3])
            length = len(ref)
            # both places must exist and not overlap, or the read cannot tell them apart
            if e > length or e - s < min_len or min(e, length - s) > max(s, length - e):
                continue
            rc = seq.upper().translate(COMPLEMENT)[::-1]
            kmers = {rc[i:i + k] for i in range(len(rc) - k + 1)}
            shared = {}
            for name, (a, b) in {"forward": (s, e), "reverse": (length - e, length - s)}.items():
                shared[name] = len(kmers & {ref[i:i + k] for i in range(a, b - k + 1)})
            if shared["forward"] != shared["reverse"]:
                votes[max(shared, key=shared.get)] += 1
            if sum(votes.values()) >= n_reads:
                break
    if not minus_reads:
        return "forward"                 # nothing depends on it
    total = sum(votes.values())
    best = max(votes, key=votes.get)
    if not total or votes[best] / total < min_agree:
        sys.exit(f"cannot tell how '-strand' coordinates are counted (votes: {votes}); is --reference the FASTA "
                 "given to badread? Otherwise set --minus-coords (reverse for Badread < 0.6.0, forward from 0.6.0)")
    print(f"'-strand' coordinates: {best} strand ({votes[best]} of {total} reads agree)", file=sys.stderr)
    return best


def forward_pieces(s, e, strand, length, minus="reverse"):
    """0-based half-open Badread interval -> 1-based inclusive forward-strand pieces."""
    pieces = [(s, min(e, length))]
    if e > length:                       # circular contig: the read ran past the end
        pieces.append((0, e - length))
    for a, b in pieces:
        if strand == "-" and minus == "reverse":
            a, b = length - b, length - a
        if b > a:
            yield a + 1, b


def segments_badread(path, lengths, minus):
    with opener(path) as fh:
        for n, line in enumerate(fh):
            if n % 4 != 0:
                continue
            read_id, _, desc = line[1:].rstrip("\n").partition(" ")
            for contig, strand, s, e in SEG.findall(desc):
                if contig not in lengths:
                    sys.exit(f"contig '{contig}' from read {read_id} is not in --reference")
                for a, b in forward_pieces(int(s), int(e), strand, lengths[contig], minus):
                    yield read_id, contig, a, b


IDENTITY = re.compile(r"read_identity=([\d.]+)%")


def write_origins(path, lengths, minus, out):
    """One PAF line per source interval of every read; junk and random reads have none."""
    with opener(path) as fh, open(out, "w") as o:
        for header in fh:
            size = len(next(fh).strip())
            next(fh), next(fh)
            read_id, _, desc = header[1:].rstrip("\n").partition(" ")
            identity = float(IDENTITY.search(desc).group(1)) / 100
            for contig, strand, s, e in SEG.findall(desc):
                for a, b in forward_pieces(int(s), int(e), strand, lengths[contig], minus):
                    span = b - a + 1
                    o.write(f"{read_id}\t{size}\t0\t{size}\t{strand}\t{contig}\t{lengths[contig]}\t{a - 1}\t{b}\t"
                            f"{round(span * identity)}\t{span}\t60\ttp:A:P\n")


def segments_paf(path, min_mapq):
    with opener(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12 or int(p[11]) < min_mapq:
                continue
            tags = dict((t[:2], t[5:]) for t in p[12:] if len(t) > 5)
            if tags.get("tp", "P") != "P":
                continue
            yield p[0], p[5], int(p[7]) + 1, int(p[8])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=["badread", "paf"], required=True)
    ap.add_argument("--input", required=True, help="Badread FASTQ(.gz) or PAF(.gz)")
    ap.add_argument("--reference", nargs="+",
                    help="badread mode: reference FASTA(s) given to badread simulate")
    ap.add_argument("--minus-coords", choices=["auto", "forward", "reverse"], default="auto",
                    help="badread mode: strand on which '-strand' intervals are counted (reverse: Badread < 0.6.0)")
    ap.add_argument("--genes", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--min-gene-cov", type=float, default=0.5)
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--origins", help="badread mode: also write the reads' source intervals as PAF")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    if a.mode == "badread" and not a.reference:
        ap.error("--mode badread needs --reference: '-strand' reads cannot be placed without contig lengths")
    index = load_genes(a.genes)
    if a.mode == "badread":
        contigs = load_reference(a.reference)
        minus = minus_coords(a.input, contigs) if a.minus_coords == "auto" else a.minus_coords
        lengths = {name: len(seq) for name, seq in contigs.items()}
        segs = segments_badread(a.input, lengths, minus)
        if a.origins:
            write_origins(a.input, lengths, minus, a.origins)
    else:
        segs = segments_paf(a.input, a.min_mapq)
    # one gene copy counts once per read: fold-back reads (and chimeras repeating a segment) align twice to
    # the same locus but are one molecule; keep the best coverage
    best = {}
    for read_id, contig, s, e in segs:
        for gene, gs, ge, frac in hits(index, contig, s, e, a.min_gene_cov):
            key = (read_id, gene, contig, gs, ge)
            best[key] = max(frac, best.get(key, 0))
    n = 0
    with open(a.out, "w") as out:
        out.write("sample\tread_id\tgene\tcontig\tgene_start\tgene_end\tcovered_frac\n")
        for (read_id, gene, contig, gs, ge), frac in best.items():
            out.write(f"{a.sample}\t{read_id}\t{gene}\t{contig}\t{gs}\t{ge}\t{frac:.3f}\n")
            n += 1
    print(f"{n} true gene observations written to {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
