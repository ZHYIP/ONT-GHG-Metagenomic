#!/usr/bin/env python3
"""
Turn the native output of outside tools into call tables for benchmark_read_level.py --outside-calls.

A call table has the columns sample, read_id, gene, one row per called copy. The rules behind every number here are
in the header of run_comparators.sh. Nothing of the pipeline's counting is used; only its column names and its
table of gene lengths are read.

  refs      marker FASTA files (Greening lab database) -> one FASTA whose names start with the gene, or with
            "other" for the markers that only compete for reads (oxidases, NxrA, PxmA, HmoA, AcrA ...)
  diamond   DIAMOND blastx tabular output on that FASTA -> call table
  hmmgenes  hmmsearch --tblout on Prodigal proteins of contigs -> gene table (contig, start, end, gene) for
            make_read_truth.py --mode paf, which then writes one row per read and gene copy half covered
  bath      bathsearch --fs --tblout on reads -> call table
"""
import argparse
import re
import sys
from itertools import groupby
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "bin"))
import ghg_read_counts as grc          # noqa: E402  (COLS and load_table only)

MARKERS = {"McrA": "mcrA", "rMcrA": "mcrA", "PmoA": "pmoA", "AmoA": "amoA", "NirK": "nirK", "NirS": "nirS",
           "NorB": "norB", "NosZ": "nosZ"}
MIN_IDENTITY = {"amoA": 60.0}          # Lappan et al. 2023, 10.1038/s41564-023-01322-0, Methods; 50 for the others
DEFAULT_IDENTITY = 50.0
# HMM NAME: (gene, loose cutoff, strict cutoff), full-sequence bit scores. Loose is METABOLIC's cutoff, which is the
# model's noise cutoff (NC); strict is the model's gathering cutoff (GA). norB and nirS have one cutoff only.
MODELS = {
    "TIGR03256": ("mcrA", 314.45, 767.75),
    "TIGR02376": ("nirK", 169.10, 296.30),
    "nirS_alignment": ("nirS", 200.0, 200.0),
    "norB_alignment": ("norB", 79.0, 79.0),
    "TIGR04246": ("nosZ", 550.0, 625.0),
    "nitrous_NosZ_RR": ("nosZ", 525.0, 625.0),       # TIGR04244
    "CH4_NH3mon_ox_A": ("cumo", 92.5, 318.15),       # TIGR03080
    "Archaeal_AmoA": ("cumo", 23.5, 25.6),           # PF12942
}
CHECKS = {"pmoA_all_mafft": "pmoA", "amoA_all_mafft": "amoA"}      # METABOLIC's pmoA.check and amoA.check


def marker_gene(path):
    """The gene of a marker file, from the marker name in its file name."""
    genes = {MARKERS[w] for w in re.split(r"[ _.]", Path(path).name) if w in MARKERS}
    if len(genes) > 1:
        sys.exit(f"{path}: more than one marker name in the file name")
    return genes.pop() if genes else "other"


def write_refs(paths, out):
    n = 0
    seen = set()
    with open(out, "w") as fh:
        for path in paths:
            gene = marker_gene(path)
            seen.add(gene)
            for line in open(path, encoding="utf-8", errors="replace"):
                if line.startswith(">"):
                    n += 1
                    fh.write(f">{gene}__{n} {line[1:].strip()}\n")
                else:
                    fh.write(re.sub(r"[^A-Za-z]", "", line) + "\n")
    missing = set(MARKERS.values()) - seen
    if missing:
        sys.exit(f"no marker file for: {', '.join(sorted(missing))}")


def not_dominated(hits):
    """MEGAN-LR's rule (Huson et al. 2018, 10.1186/s13062-018-0208-7): a hit is dropped when a hit with a higher
    score on the same strand covers more than half of it. As in MEGAN 6.25.10 (IntervalTree4Matches.java) only a
    hit that is kept itself can drop another one, and of equal scores the shorter hit is kept, so that two equal
    references are one copy. Hits start with lo, hi, strand, score."""
    kept = []
    for h in sorted(hits, key=lambda h: (-h[3], h[1] - h[0])):
        half = (h[1] - h[0] + 1) / 2
        if not any(g[2] == h[2] and min(g[1], h[1]) - max(g[0], h[0]) + 1 > half for g in kept):
            kept.append(h)
    return kept


def diamond_calls(path, min_subject_cover):
    """(read, gene) per copy: the best hit of each read region, kept when it is one of the seven genes and passes the
    marker's identity and the share of the reference it covers. Decoys win their region before any filter."""
    col = {c: i for i, c in enumerate(grc.COLS)}
    with open(path) as fh:
        rows = (line.rstrip("\n").split("\t") for line in fh)
        for read, group in groupby(rows, key=lambda p: p[col["qseqid"]]):
            hits = []
            for p in group:
                a, b = int(p[col["qstart"]]), int(p[col["qend"]])
                cover = 100 * (abs(b - a) + 1) / 3 / int(p[col["slen"]])     # 2.1.10 reports no sstart/send here
                hits.append((min(a, b), max(a, b), "+" if a < b else "-", float(p[col["bitscore"]]),
                             p[col["sseqid"]].split("__")[0], float(p[col["pident"]]), cover))
            for h in sorted(not_dominated(hits)):
                if h[4] != "other" and h[5] >= MIN_IDENTITY.get(h[4], DEFAULT_IDENTITY) and h[6] >= min_subject_cover:
                    yield read, h[4]


def table_rows(path):
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                yield line.split()


def cumo_gene(checks):
    """METABOLIC's split of the copper monooxygenases: the check model with the higher score, none without a score."""
    p, a = checks.get("pmoA", 0.0), checks.get("amoA", 0.0)
    return "pmoA" if p >= a and p > 0 else "amoA" if a > 0 else None


def model(name):
    if name not in MODELS and name not in CHECKS:
        sys.exit(f"unknown model {name}")
    return MODELS.get(name)


def hmm_genes(path, strict):
    """(contig, start, end, gene, protein) of every protein with a model above its cutoff. Coordinates come from the
    Prodigal header, which hmmsearch repeats in the last column ("# start # end # strand # ID=...")."""
    best, checks, place = {}, {}, {}
    for p in table_rows(path):
        protein, name, score = p[0], p[2], float(p[5])
        place[protein] = (int(p[19]), int(p[21]))
        m = model(name)
        if m is None:
            checks.setdefault(protein, {})[CHECKS[name]] = score
        elif score >= m[2 if strict else 1] and score > best.get(protein, ("", 0.0))[1]:
            best[protein] = (m[0], score)
    for protein, (gene, _) in best.items():
        gene = cumo_gene(checks.get(protein, {})) if gene == "cumo" else gene
        if gene:
            yield (protein.rsplit("_", 1)[0], *place[protein], gene, protein)


def bath_calls(paths, strict, gene_len):
    """(read, gene) per copy: hits above the model's cutoff that cover half of the gene (aligned model positions
    against the gene's protein length, as the norB model is longer than most NorB), one per read region."""
    hits, checks = {}, {}
    for path in paths:
        for p in table_rows(path):
            read, name, h_lo, h_hi, a, b, score = (p[1], p[3], int(p[6]), int(p[7]), int(p[9]), int(p[10]),
                                                   float(p[12]))
            span = (min(a, b), max(a, b), "+" if a < b else "-", score)
            m = model(name)
            if m is None:
                checks.setdefault(read, []).append((*span, CHECKS[name]))
            elif score >= m[2 if strict else 1]:
                hits.setdefault(read, []).append((*span, m[0], h_hi - h_lo + 1))
    for read, rows in hits.items():
        for lo, hi, strand, _, gene, length in sorted(not_dominated(rows)):
            if gene == "cumo":
                here = {}
                for c in checks.get(read, []):
                    if c[2] == strand and min(c[1], hi) - max(c[0], lo) + 1 > (hi - lo + 1) / 2:
                        here[c[4]] = max(c[3], here.get(c[4], 0.0))
                gene = cumo_gene(here)
            if gene and length >= gene_len[gene] / 2:
                yield read, gene


def write_table(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("refs")
    p.add_argument("fasta", nargs="+")
    p.add_argument("--out", required=True)
    p = sub.add_parser("diamond")
    p.add_argument("hits")
    p.add_argument("--min-subject-cover", type=float, required=True, help="percent of the reference")
    p = sub.add_parser("hmmgenes")
    p.add_argument("tblout")
    q = sub.add_parser("bath")
    q.add_argument("tblout", nargs="+")
    q.add_argument("--gene-lengths", required=True, help="assets/ghg_gene_lengths.tsv")
    for x in (p, q):
        x.add_argument("--cutoffs", choices=["loose", "strict"], required=True)
    for x in (sub.choices["diamond"], q):
        x.add_argument("--sample", required=True)
    for x in (sub.choices["diamond"], p, q):
        x.add_argument("--out", required=True)
    a = ap.parse_args()

    if a.cmd == "refs":
        write_refs(a.fasta, a.out)
    elif a.cmd == "hmmgenes":
        write_table(a.out, ["contig", "start", "end", "gene", "protein"],
                    sorted(hmm_genes(a.tblout, a.cutoffs == "strict")))
    else:
        calls = (diamond_calls(a.hits, a.min_subject_cover) if a.cmd == "diamond" else
                 bath_calls(a.tblout, a.cutoffs == "strict", grc.load_table(a.gene_lengths, "gene", "aa_length", float)))
        write_table(a.out, ["sample", "read_id", "gene"], ((a.sample, *c) for c in calls))


if __name__ == "__main__":
    main()
