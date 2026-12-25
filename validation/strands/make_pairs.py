#!/usr/bin/env python3
"""make_pairs.py <refs.fasta> <genes.tsv> <outdir>: contigs with an inverted pair of each truth gene (README.md), as refs.fasta and genes.tsv."""
import csv
import sys
from pathlib import Path

FLANK, SIDE, SPACER = 3000, 500, 2000
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def inverted_pair(seq, start, end):
    """(contig, first copy, second copy) for the gene at start..end (1-based, inclusive); None when the sequence is too short."""
    a, b = start - 1 - SIDE, end + SIDE                      # the block: gene and 500 bp on either side
    if a - FLANK < 0 or b + SPACER + FLANK > len(seq):
        return None
    block, n = seq[a:b], b - a
    contig = seq[a - FLANK:a] + block + seq[b:b + SPACER] + rc(block) + seq[b + SPACER:b + SPACER + FLANK]
    size, first = end - start + 1, FLANK + SIDE + 1
    second = FLANK + n + SPACER + SIDE + 1                   # the block is symmetric around the gene, so SIDE again
    return contig, (first, first + size - 1), (second, second + size - 1)


def main():
    seqs, out = read_fasta(sys.argv[1]), Path(sys.argv[3])
    rows = list(csv.DictReader(open(sys.argv[2]), delimiter="\t"))
    made, left_out = [], []
    for k, r in enumerate(rows):
        s, e = int(r["start"]), int(r["end"])
        lo, hi = s - SIDE - FLANK, e + SIDE + SPACER + FLANK
        near = any(q is not r and q["contig"] == r["contig"] and int(q["start"]) <= hi and int(q["end"]) >= lo for q in rows)
        p = None if near else inverted_pair(seqs[r["contig"]], s, e)
        (left_out if p is None else made).append((k, r, p))
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "refs.fasta", "w") as fa, open(out / "genes.tsv", "w") as g:
        g.write("contig\tstart\tend\tgene\tgenome\n")
        for k, r, (contig, *copies) in made:
            name = f"{r['genome']}__pair{k}"
            fa.write(f">{name}\n{contig}\n")
            for a, b in copies:
                g.write(f"{name}\t{a}\t{b}\t{r['gene']}\t{r['genome']}\n")
    print(f"{len(made)} inverted pairs, {len(left_out)} genes left out: " + ", ".join(f"{r['genome']} {r['gene']}" for _, r, _ in left_out))


if __name__ == "__main__":
    main()
