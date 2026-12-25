#!/usr/bin/env python3
"""compare.py <workdir> <acceptance_criteria.yaml> <outdir>: counts of both arms, differing calls, and the verdict by README.md."""
import csv
import sys
from pathlib import Path

import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "scripts"), str(HERE.parent)]
from make_pairs import read_fasta, rc             # noqa: E402
from max_hsps.compare import judge                # noqa: E402
from panel_verdicts import GENES, counts          # noqa: E402
from score_read_level import load_calls           # noqa: E402

PAIRS, WHOLE, ARMS = "inverted_pairs_v1", ("kofam_truth_v1", "msa1002", "d6322"), ("pipeline", "strands")
PARTS = {"pipeline": ("both",), "strands": ("plus", "minus")}
STARTS, STOPS = {"ATG", "GTG", "TTG"}, {"TAA", "TAG", "TGA"}


def orientation(gene):
    """+1 when the sequence reads as a protein as it stands, -1 when its reverse complement does: fewer stop codons before the last codon,
    then a stop codon at the end, then a start codon."""
    def faults(s):
        codons = [s[i:i + 3] for i in range(0, len(s) - 2, 3)]
        return sum(c in STOPS for c in codons[:-1]), codons[-1] not in STOPS, codons[0] not in STARTS
    return 1 if faults(gene) <= faults(rc(gene)) else -1


def pair_reads(truth, seqs):
    """Reads that hold two true copies of one gene of one contig: ({(read, gene)} opposite, {(read, gene)} same orientation)."""
    opposite, same, known = set(), set(), {}
    for (read, gene, contig), t in truth.groupby(["read_id", "gene", "contig"]):
        signs = []
        for a, b in {(int(a), int(b)) for a, b in zip(t["gene_start"], t["gene_end"])}:
            if (contig, a, b) not in known:
                known[contig, a, b] = orientation(seqs[contig][a - 1:b])
            signs.append(known[contig, a, b])
        if len(signs) > 1:
            (opposite if len(set(signs)) == 2 else same).add((read, gene))
    return opposite, same


def needed(true, found):
    """Point A: found = {arm: right copies} on the reads with both copies. Returns the failed points."""
    miss = true - found["pipeline"]
    bad = [] if found["pipeline"] < 0.95 * true else [f"A: the pipeline's search finds {found['pipeline']} of {true} copies, 95 % or more"]
    if found["strands"] - found["pipeline"] < 0.5 * miss:
        bad.append(f"A: the two-strand search finds {found['strands'] - found['pipeline']} of the {miss} missed copies, less than half")
    return bad


def main():
    w, out = Path(sys.argv[1]), Path(sys.argv[3])
    pmin = {g: c["precision_min"] for g, c in yaml.safe_load(open(sys.argv[2]))["read_level"].items()}
    table, runs, diff, pairs, failed = [], [], [], [], []
    for s in (PAIRS, *WHOLE):
        truth = pd.read_csv(w / s / "truth/truth.tsv", sep="\t", dtype=str)
        truth = truth[truth["gene"].isin(GENES)].assign(disputed=False)
        paf = (line.split("\t", 12) for line in open(w / s / "truth/reads.paf"))
        placed = {f[0] for f in paf if int(f[11]) >= 20}
        fasta = next(p for p in (w / s / x for x in ("refs.fasta", "panel/refs.fasta", "refs/all.fasta")) if p.exists())
        two = dict(zip(("opposite", "same"), pair_reads(truth, read_fasta(fasta))))
        c, sec, mem = {}, {}, {}
        for a in ARMS:
            calls = load_calls(w / s / a / "calls.tsv.gz")
            c[a] = calls[calls["gene"].isin(GENES) & calls["read_id"].isin(placed)]
            t = [next(csv.DictReader(open(w / s / a / f"time_{p}.tsv"), delimiter="\t")) for p in (*PARTS[a], "foldback")]
            sec[a], mem[a] = sum(float(x["seconds"]) for x in t[:-1]), max(float(x["peak_GB"]) for x in t[:-1])
            fold = pd.read_csv(w / s / a / f"{s}.foldback.tsv", sep="\t")
            hits = sum(1 for _ in open(w / s / a / f"{s}.ghg_hits.tsv"))
            runs.append([s, a, int(sec[a]), mem[a], hits, len(fold), int(fold["foldback"].sum()), t[-1]["seconds"], len(calls)])
        n = {a: counts(c[a], truth) for a in ARMS}
        table += [[s, g, *n["pipeline"][g][:3], *n["strands"][g][:3]] for g in GENES if any(n["pipeline"][g] + n["strands"][g])]
        size = {a: c[a].groupby(["read_id", "gene"]).size() for a in ARMS}
        size["true"] = truth.groupby(["read_id", "gene"]).size()
        d = pd.DataFrame(size).fillna(0).astype(int)
        if s != PAIRS:
            diff += [[s, *k, *v] for k, v in zip(d.index, d[["true", *ARMS]].values.tolist()) if v[1] != v[2]]
        for kind, keys in two.items():
            x = d[d.index.isin(keys)]
            right = {a: int(x[["true", a]].min(axis=1).sum()) for a in ARMS}
            pairs.append([s, kind, len(x), int(x["true"].sum()), *right.values()])
            if (s, kind) == (PAIRS, "opposite"):
                failed += needed(int(x["true"].sum()), right)
        if s != PAIRS:
            failed += [f"B, {s}, {x}" for x in judge({g: (n["pipeline"][g][:2], n["strands"][g][:2]) for g in GENES},
                                                     tuple(sec[a] for a in ARMS), tuple(mem[a] for a in ARMS), pmin)]
    for name, head, rows in (("counts.tsv", "sample gene tp_pipeline fp_pipeline fn_pipeline tp_strands fp_strands fn_strands", table),
                             ("pairs.tsv", "sample orientation reads true_copies right_pipeline right_strands", pairs),
                             ("runs.tsv", "sample arm seconds peak_GB hits foldback_candidates foldback_reads foldback_seconds calls", runs),
                             ("changed.tsv", "sample read_id gene true pipeline strands", diff)):
        pd.DataFrame(rows, columns=head.split()).to_csv(out / name, sep="\t", index=False)
    print("recommended" if not failed else "not recommended:\n" + "\n".join(failed))


if __name__ == "__main__":
    main()
