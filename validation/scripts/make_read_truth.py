#!/usr/bin/env python3
"""
Build read-level gene truth using the pipeline's counting unit:
a read is a true observation of gene g when it covers >= --min-gene-cov of g.

Modes
  badread : simulated reads; source coordinates parsed from Badread read headers
            (e.g. "NC_000913.3,+strand,12345-23456"; chimeras carry several segments,
            each scored separately; junk/random reads carry no segment and get no truth)
  paf     : real reads (e.g. the D6331 mock) mapped with `minimap2 -c -x map-ont`;
            primary alignments with MAPQ >= --min-mapq only

Gene table (TSV with header): contig, start, end, gene  [+ optional clade, genome]
  1-based inclusive coordinates of every confirmed target-gene copy
  (built by placement-based annotation, see validation/README.md)

Output TSV: sample, read_id, gene, contig, gene_start, gene_end, covered_frac
"""
import argparse
import bisect
import gzip
import re
import sys
from collections import defaultdict

SEG = re.compile(r"([^\s,]+),([+-])strand,(\d+)-(\d+)")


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


def segments_badread(path):
    with opener(path) as fh:
        for n, line in enumerate(fh):
            if n % 4 != 0:
                continue
            read_id, _, desc = line[1:].rstrip("\n").partition(" ")
            for contig, _strand, s, e in SEG.findall(desc):
                # Badread reports 0-based half-open positions; convert to 1-based inclusive
                yield read_id, contig, int(s) + 1, int(e)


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
    ap.add_argument("--genes", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--min-gene-cov", type=float, default=0.5)
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    index = load_genes(a.genes)
    segs = (segments_badread(a.input) if a.mode == "badread"
            else segments_paf(a.input, a.min_mapq))
    n = 0
    with open(a.out, "w") as out:
        out.write("sample\tread_id\tgene\tcontig\tgene_start\tgene_end\tcovered_frac\n")
        for read_id, contig, s, e in segs:
            for gene, gs, ge, frac in hits(index, contig, s, e, a.min_gene_cov):
                out.write(f"{a.sample}\t{read_id}\t{gene}\t{contig}\t{gs}\t{ge}\t{frac:.3f}\n")
                n += 1
    print(f"{n} true gene observations written to {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
