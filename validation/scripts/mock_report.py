#!/usr/bin/env python3
"""Scoring inputs and extra checks for a public mock community, fixed before its reads are run.

  mock_report.py split   --paf reads.paf --refs refs/*.fasta --truth truth.tsv --calls ghg_reads_calls.tsv.gz
                         [--min-cov 3] [--min-mapq 20] --outdir score/
  mock_report.py summary --outdir score/ --criteria acceptance_criteria.yaml [--suspects nirk_unsupported.txt] [--min-copies 0]

split writes, from the reads' minimap2 alignments to the references (primary, MAPQ >= --min-mapq):
  genomes.tsv        per genome: length, mapped reads, observed coverage, median read identity, above_lod,
                     reference_mismatch (median identity < 0.95)
  calls_mapped.tsv   calls on reads that align to a reference (scored); calls_unmapped.tsv (reported only)
  truth_lod.tsv      truth on genomes at >= --min-cov observed coverage (criteria: recall is scored on
  calls_lod.tsv      carriers above the LOD, 3x carrier coverage) and the calls on those genomes' reads
  read_genome.tsv    read -> genome of its best primary alignment; truth_all.tsv  the full truth
Then score_read_level.py runs twice: precision on calls_mapped vs truth.tsv, recall on calls_lod vs truth_lod.

summary reads score_precision.tsv and score_recall.tsv and writes summary.tsv / summary.md. The genes are those of the criteria
file's read_level, so another gene set needs only its own criteria file (validation/generality/sulfur_criteria.yaml):
  per gene: precision (mapped reads), recall (carriers above LOD), verdict against the criteria ("too few" below --min-copies
  true copies on carriers above LOD);
  chemistry: median identity of aligned reads (>= 0.975 = R10-class; the claim under test is R10.4.1);
  abundance: per carrier genome x gene above LOD, counted vs true copies (criteria 'abundance');
  fold-back rule (R37): uncounted 'foldback' regions, and whether each was a false or a true copy;
  nirK on Deinococcus radiodurans (open item 2): counted nirK calls on its reads and their DB entries.
"""
import argparse
import gzip
import math
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

GENES = ["mcrA", "pmoA", "amoA", "nirK", "nirS", "norB", "nosZ"]


def opener(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def loglog_slope(true, counted, true_offset=0.5):
    """Slope of log10(counted + 0.5) on log10(true + 0.5), the same 0.5 as in log2_error: equal counts give 1.
    Until 2026-12-24 only counted got the 0.5 (true_offset=0), which put a perfect count below 1 at low copy numbers."""
    return float(np.polyfit(np.log10(true + true_offset), np.log10(counted + 0.5), 1)[0])


def genome_of(contig):
    return contig.split("__")[0]


def fasta_lengths(paths):
    lengths = {}
    for path in paths:
        name = None
        with opener(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    lengths[name] = 0
                elif name:
                    lengths[name] += len(line.strip())
    return lengths


def read_paf(path, min_mapq):
    rows = []
    with opener(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            tags = dict((t[:2], t[5:]) for t in p[12:] if len(t) > 5)
            if tags.get("tp", "P") != "P" or int(p[11]) < min_mapq:
                continue
            rows.append((p[0], genome_of(p[5]), int(p[8]) - int(p[7]), int(p[9]) / max(1, int(p[10])), int(p[10])))
    return pd.DataFrame(rows, columns=["read_id", "genome", "tspan", "identity", "block"])


def split(a):
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    lengths = pd.Series(fasta_lengths(a.refs))
    glen = lengths.groupby([genome_of(c) for c in lengths.index]).sum()
    aln = read_paf(a.paf, a.min_mapq)
    best = aln.sort_values("block", ascending=False).drop_duplicates("read_id")
    best[["read_id", "genome"]].to_csv(out / "read_genome.tsv", sep="\t", index=False)
    g = pd.DataFrame({"length": glen})
    g["mapped_reads"] = best.groupby("genome").size()
    g["coverage"] = aln.groupby("genome")["tspan"].sum() / g["length"]
    g["median_identity"] = best.groupby("genome")["identity"].median()
    g = g.fillna({"mapped_reads": 0, "coverage": 0.0}).rename_axis("genome")
    g["above_lod"] = g["coverage"] >= a.min_cov
    g["reference_mismatch"] = g["median_identity"] < 0.95     # reads differ from the listed reference genome
    g.to_csv(out / "genomes.tsv", sep="\t", float_format="%.4f")
    (out / "overall_identity.txt").write_text(f"{best['identity'].median():.4f}\n")

    calls = pd.read_csv(a.calls, sep="\t", dtype=str, keep_default_na=False)
    mapped = calls["read_id"].isin(set(best["read_id"]))
    calls[mapped].to_csv(out / "calls_mapped.tsv", sep="\t", index=False)
    calls[~mapped].to_csv(out / "calls_unmapped.tsv", sep="\t", index=False)
    truth = pd.read_csv(a.truth, sep="\t", dtype=str)
    truth.to_csv(out / "truth_all.tsv", sep="\t", index=False)
    lod_genomes = set(g.index[g["above_lod"]])
    truth[truth["contig"].map(genome_of).isin(lod_genomes)].to_csv(out / "truth_lod.tsv", sep="\t", index=False)
    lod_reads = set(best.loc[best["genome"].isin(lod_genomes), "read_id"])
    calls[calls["read_id"].isin(lod_reads)].to_csv(out / "calls_lod.tsv", sep="\t", index=False)


def md_table(df):
    fmt = lambda v: f"{v:.4f}" if isinstance(v, float) else str(v)
    lines = ["| " + " | ".join(df.columns) + " |", "|" + "---|" * len(df.columns)]
    return "\n".join(lines + ["| " + " | ".join(fmt(v) for v in r) + " |" for r in df.itertuples(index=False)])


def summary(a):
    out = Path(a.outdir)
    crit = yaml.safe_load(open(a.criteria))
    genes = list(crit["read_level"])
    prec = pd.read_csv(out / "score_precision.tsv", sep="\t").set_index("gene")
    rec = pd.read_csv(out / "score_recall.tsv", sep="\t").set_index("gene")
    rows = []
    for gene in genes:
        c = crit["read_level"][gene]
        tp_p, fp = int(prec.loc[gene, "tp"]), int(prec.loc[gene, "fp"])
        tp_r, fn = int(rec.loc[gene, "tp"]), int(rec.loc[gene, "fn"])
        p = tp_p / (tp_p + fp) if tp_p + fp else math.nan
        r = tp_r / (tp_r + fn) if tp_r + fn else math.nan
        if tp_p + fp + tp_r + fn == 0:
            verdict = "no_data"
        elif tp_r + fn == 0:
            verdict = "no_true_copies: precision only" + ("" if fp == 0 else f" ({fp} false calls)")
        elif tp_r + fn < a.min_copies:
            verdict = f"too few: {tp_r + fn} true copies"
        else:
            ok = (math.isnan(p) or p >= c["precision_min"]) and r >= c["recall_min"]
            verdict = "pass" if ok else "fail"
        rows.append(dict(gene=gene, tp=tp_p, fp=fp, precision=p, tp_lod=tp_r, fn_lod=fn, recall=r,
                         precision_min=c["precision_min"], recall_min=c["recall_min"], verdict=verdict))
    s = pd.DataFrame(rows)
    s.to_csv(out / "summary.tsv", sep="\t", index=False, float_format="%.4f")

    ident = float((out / "overall_identity.txt").read_text())
    rg = pd.read_csv(out / "read_genome.tsv", sep="\t", dtype=str).set_index("read_id")["genome"]
    calls = pd.read_csv(out / "calls_mapped.tsv", sep="\t", dtype=str, keep_default_na=False)
    truth = pd.read_csv(out / "truth_lod.tsv", sep="\t", dtype=str)
    g = pd.read_csv(out / "genomes.tsv", sep="\t").set_index("genome")

    # abundance: carrier genome x gene above LOD, counted copies vs true copies
    counted = calls[(calls["counted"] == "1") & calls["gene"].isin(genes)]
    cnt = counted.assign(genome=counted["read_id"].map(rg)).groupby(["genome", "gene"]).size()
    tru = truth.assign(genome=truth["contig"].map(genome_of)).groupby(["genome", "gene"]).size()
    ab = pd.concat([cnt.rename("counted"), tru.rename("true")], axis=1).fillna(0)
    ab = ab[ab["true"] > 0]
    ab["log2_error"] = np.log2((ab["counted"] + 0.5) / (ab["true"] + 0.5))
    ab.to_csv(out / "abundance.tsv", sep="\t", float_format="%.4f")
    ac = crit["abundance"]
    ab_line = "no carrier above LOD"
    if len(ab):
        med = float(ab["log2_error"].abs().median())
        ab_line = f"median |log2 error| {med:.3f} over {len(ab)} carrier genome x gene pairs (max {ac['median_abs_log2_error_max']})"
        if len(ab) >= 4:
            slope, old = loglog_slope(ab["true"], ab["counted"]), loglog_slope(ab["true"], ab["counted"], true_offset=0)
            rho = float(pd.Series(ab["true"]).rank().corr(pd.Series(ab["counted"]).rank()))
            ab_line += (f"; log-log slope {slope:.3f} (range {ac['loglog_slope_range']}; "
                        f"{old:.3f} by the rule before 2026-12-24, 0.5 on counted only); "
                        f"Spearman {rho:.3f} (min {ac['spearman_min']})")

    # fold-back rule (R37): was each uncounted region a false or a true copy?
    fb = calls[calls["note"] == "foldback"] if "note" in calls.columns else calls.iloc[:0]
    tcount = pd.read_csv(out / "truth_all.tsv", sep="\t", dtype=str).groupby(["read_id", "gene"]).size()
    ccount = calls[calls["counted"] == "1"].groupby(["read_id", "gene"]).size()
    wrongly = sum(1 for (rid, gene), _ in fb.groupby(["read_id", "gene"])
                  if tcount.get((rid, gene), 0) > ccount.get((rid, gene), 0))
    fb_line = f"{len(fb)} regions left uncounted as fold-back; {wrongly} of the reads lost a true copy by it"

    # nirK on Deinococcus radiodurans (open item 2)
    dei = counted[(counted["gene"] == "nirK") & (counted["read_id"].map(rg) == "Deinococcus_radiodurans")]
    dei_true = int((truth["gene"].eq("nirK") & truth["contig"].map(genome_of).eq("Deinococcus_radiodurans")).sum())
    dei_line = (f"D. radiodurans coverage {g.loc['Deinococcus_radiodurans', 'coverage']:.1f}x; "
                f"{len(dei)} counted nirK calls on its reads, {dei_true} true nirK copies on them"
                if "Deinococcus_radiodurans" in g.index else "D. radiodurans not in this mock")
    if len(dei) and a.suspects:
        sus = {l.strip() for l in open(a.suspects) if l.strip()}
        dei_line += f"; {dei['sseqid'].isin(sus).sum()} of these calls hit an entry on the unsupported-nirK list"
    dei[["read_id", "sseqid", "pident", "bitscore"]].to_csv(out / "deinococcus_nirk_calls.tsv", sep="\t", index=False)

    unm = pd.read_csv(out / "calls_unmapped.tsv", sep="\t", dtype=str, keep_default_na=False)
    unm = unm[(unm["counted"] == "1") & unm["gene"].isin(genes)].groupby("gene").size()
    md = ["# Mock community summary", "",
          f"Chemistry: median identity of aligned reads {ident:.4f} "
          f"({'R10-class' if ident >= 0.975 else 'below R10-class: not evidence for the R10.4.1 claim'})", "",
          md_table(s), "",
          f"Abundance: {ab_line}", "", f"Fold-back rule (R37): {fb_line}", "", f"Open item 2: {dei_line}", "",
          "Counted calls on reads that align to no reference (not scored): "
          + (", ".join(f"{k} {v}" for k, v in unm.items()) or "none"), ""]
    (out / "summary.md").write_text("\n".join(md))
    print("\n".join(md))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("split")
    p.add_argument("--paf", required=True)
    p.add_argument("--refs", nargs="+", required=True)
    p.add_argument("--truth", required=True)
    p.add_argument("--calls", required=True)
    p.add_argument("--min-cov", type=float, default=3.0)
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--outdir", required=True)
    s = sub.add_parser("summary")
    s.add_argument("--outdir", required=True)
    s.add_argument("--criteria", required=True)
    s.add_argument("--suspects")
    s.add_argument("--min-copies", type=int, default=0)
    a = ap.parse_args()
    split(a) if a.cmd == "split" else summary(a)


if __name__ == "__main__":
    main()
