#!/usr/bin/env python3
"""
Score MAGs from a mock community against its reference genomes, and check that expected gene carriers
are recovered as MAGs that carry the gene.

Inputs
  --paf        minimap2 -x asm5 alignments of all MAG contigs (query) to the references (target);
               reference names must be <genome>__<contig>, as in the mock's reference FASTA
  --bins       MAG FASTA files (file name without extension = MAG id)
  --ref-sizes  TSV genome, size_bp
  --expected   TSV genome, gene: carriers that must be recovered (e.g. Methanobrevibacter_smithii mcrA)
  --mag-genes  optional ghg/mag_ghg_genes.tsv; gene presence of each MAG is taken from it
  --min-completeness / --max-contamination: MAG quality bar (criteria mag_level: 90 / 5)

A MAG's genome is the reference receiving most of its aligned bases. Completeness = share of that genome
covered by the MAG's alignments; contamination = share of the MAG's aligned bases on other genomes.
Outputs <out>_mags.tsv (one row per MAG) and <out>_carriers.tsv (one row per expected carrier).
"""
import argparse
import gzip
import os
import re
from collections import defaultdict

import pandas as pd


def read_contigs(path):
    names = []
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as fh:
        for line in fh:
            if line.startswith(">"):
                names.append(line[1:].split()[0])
    return names


def union_len(iv):
    total, end = 0, -1
    for s, e in sorted(iv):
        if e <= end:
            continue
        total += e - max(s, end)
        end = e
    return total


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--paf", required=True)
    ap.add_argument("--bins", nargs="+", required=True)
    ap.add_argument("--ref-sizes", required=True)
    ap.add_argument("--expected", required=True)
    ap.add_argument("--mag-genes")
    ap.add_argument("--min-completeness", type=float, default=90)
    ap.add_argument("--max-contamination", type=float, default=5)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    contig2mag = {}
    for f in a.bins:
        mag = re.sub(r"\.(fa|fna|fasta)(\.gz)?$|\.gz$", "", os.path.basename(f))   # m1.fa.gz -> m1
        for c in read_contigs(f):
            contig2mag[c] = mag
    size = pd.read_csv(a.ref_sizes, sep="\t", header=None, names=["genome", "size"]).set_index("genome")["size"]

    aligned = defaultdict(lambda: defaultdict(int))          # mag -> genome -> aligned query bp
    ref_iv = defaultdict(lambda: defaultdict(list))          # mag -> genome -> target intervals (genome-wide)
    offset = defaultdict(int)
    with open(a.paf) as fh:
        for line in fh:
            f = line.split("\t")
            mag = contig2mag.get(f[0])
            if mag is None or (len(f) > 12 and "tp:A:S" in line):
                continue
            genome = f[5].split("__")[0]
            aligned[mag][genome] += int(f[3]) - int(f[2])
            key = f[5]
            if key not in offset:
                offset[key] = 10 ** 10 * (len(offset) + 1)        # keep contigs of one genome apart
            ref_iv[mag][genome].append((offset[key] + int(f[7]), offset[key] + int(f[8])))

    genes = None
    if a.mag_genes:
        genes = pd.read_csv(a.mag_genes, sep="\t", index_col=0)
    rows = []
    for mag in sorted(set(contig2mag.values())):
        by = aligned.get(mag, {})
        tot = sum(by.values())
        if not tot:
            rows.append({"mag": mag, "genome": "", "completeness": 0.0, "contamination": 0.0, "passes": False})
            continue
        g = max(by, key=by.get)
        comp = 100 * union_len(ref_iv[mag][g]) / size.get(g, float("nan"))
        cont = 100 * (tot - by[g]) / tot
        rows.append({"mag": mag, "genome": g, "completeness": round(comp, 2), "contamination": round(cont, 2),
                     "passes": comp >= a.min_completeness and cont <= a.max_contamination})
    mags = pd.DataFrame(rows)
    mags.to_csv(f"{a.out}_mags.tsv", sep="\t", index=False)

    exp = pd.read_csv(a.expected, sep="\t", comment="#")
    out = []
    for r in exp.itertuples():
        m = mags[mags.genome == r.genome].sort_values("completeness", ascending=False)
        best = m.iloc[0] if len(m) else None
        called = None
        if best is not None and genes is not None and best.mag in genes.index and r.gene in genes.columns:
            called = int(genes.at[best.mag, r.gene]) > 0
        out.append({"genome": r.genome, "gene": r.gene, "best_mag": "" if best is None else best.mag,
                    "completeness": None if best is None else best.completeness,
                    "contamination": None if best is None else best.contamination,
                    "mag_passes": bool(best is not None and best.passes), "gene_called": called})
    car = pd.DataFrame(out)
    car.to_csv(f"{a.out}_carriers.tsv", sep="\t", index=False)
    print(car.to_string(index=False))


if __name__ == "__main__":
    main()
