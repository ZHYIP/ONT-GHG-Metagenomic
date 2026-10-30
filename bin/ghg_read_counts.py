#!/usr/bin/env python3
"""
Count CH4 / N2O marker-gene copies on ONT reads from DIAMOND --long-reads output.

A long read can carry several genes. Hits are grouped by read; overlapping hits on
the same read region are collapsed to the best-scoring one (that region = one gene
copy). Regions whose best hit is a non-target homolog (IDs absent from id2gene,
as in the NCycDB/MCycDB design) are discarded rather than counted as a target.

Outputs:
  <prefix>_counts.tsv   gene x sample, raw copy counts
  <prefix>_per_Gb.tsv   gene x sample, copies per Gb of clean (host-removed) bases
  <prefix>_summary.tsv  per-sample totals
  --per-read-out FILE   optional: every collapsed read region and its call
                        (sample, read_id, qstart, qend, gene, sseqid, pident, bitscore);
                        used by validation/scripts/score_read_level.py
"""
import argparse
import os
from collections import defaultdict

import pandas as pd

COLS = ["qseqid", "sseqid", "pident", "length", "qstart", "qend",
        "sstart", "send", "evalue", "bitscore", "slen"]
NON_TARGET = "__non_target__"


def load_id2gene(path):
    m = {}
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0] and not parts[0].startswith("#"):
                m[parts[0]] = parts[1]
    return m


def overlap_frac(a, b):
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    ov = max(0, hi - lo + 1)
    return ov / min(a[1] - a[0] + 1, b[1] - b[0] + 1)


def count_file(path, id2gene, max_overlap, calls=None, sample=None):
    counts = defaultdict(int)
    non_target = 0
    if os.path.getsize(path) == 0:
        return counts, non_target
    df = pd.read_csv(path, sep="\t", names=COLS, header=None,
                     dtype={"qseqid": str, "sseqid": str})
    df["gene"] = df["sseqid"].map(id2gene).fillna(NON_TARGET)
    df["lo"] = df[["qstart", "qend"]].min(axis=1)
    df["hi"] = df[["qstart", "qend"]].max(axis=1)
    df = df.sort_values(["qseqid", "bitscore"], ascending=[True, False])

    for _, grp in df.groupby("qseqid", sort=False):
        kept = []
        for row in grp.itertuples(index=False):
            lo, hi, gene = row.lo, row.hi, row.gene
            if all(overlap_frac((lo, hi), k) <= max_overlap for k in kept):
                kept.append((lo, hi))
                if calls is not None:
                    calls.append((sample, row.qseqid, lo, hi,
                                  "non_target" if gene == NON_TARGET else gene,
                                  row.sseqid, row.pident, row.bitscore))
                if gene == NON_TARGET:
                    non_target += 1
                else:
                    counts[gene] += 1
    return counts, non_target


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", nargs="+", required=True)
    ap.add_argument("--id2gene", required=True)
    ap.add_argument("--read-stats", required=True,
                    help="read_retention.tsv (stage host_removed is used) or a per-sample stats table")
    ap.add_argument("--max-overlap", type=float, default=0.5)
    ap.add_argument("--out-prefix", default="ghg_reads")
    ap.add_argument("--per-read-out", help="optional TSV(.gz) of per-read calls")
    a = ap.parse_args()

    id2gene = load_id2gene(a.id2gene)
    stats = pd.read_csv(a.read_stats, sep="\t")
    if "stage" in stats.columns:  # contract: per-Gb denominator = host_removed bases
        stats = stats[stats["stage"] == "host_removed"].rename(
            columns={"reads": "num_seqs", "bases": "sum_len"})
    stats = stats.set_index("sample")

    all_counts, summary, gb_exact = {}, [], {}
    calls = [] if a.per_read_out else None
    for f in a.hits:
        sample = os.path.basename(f).replace(".ghg_hits.tsv", "")
        counts, non_target = count_file(f, id2gene, a.max_overlap, calls, sample)
        all_counts[sample] = counts
        gb = stats.loc[sample, "sum_len"] / 1e9 if sample in stats.index else float("nan")
        gb_exact[sample] = gb          # unrounded: the per-Gb denominator
        summary.append({
            "sample": sample,
            "clean_reads": stats.loc[sample, "num_seqs"] if sample in stats.index else None,
            "clean_bases": stats.loc[sample, "sum_len"] if sample in stats.index else None,
            "clean_Gb": round(gb, 4),
            "target_gene_copies": sum(counts.values()),
            "non_target_regions": non_target,
        })

    counts_df = (pd.DataFrame(all_counts).fillna(0).astype(int)
                 .sort_index().rename_axis("gene"))
    gb = pd.Series(gb_exact)
    per_gb = counts_df.div(gb[counts_df.columns], axis=1).round(3)

    counts_df.to_csv(f"{a.out_prefix}_counts.tsv", sep="\t")
    per_gb.to_csv(f"{a.out_prefix}_per_Gb.tsv", sep="\t")
    pd.DataFrame(summary).to_csv(f"{a.out_prefix}_summary.tsv", sep="\t", index=False)
    if calls is not None:
        pd.DataFrame(calls, columns=["sample", "read_id", "qstart", "qend", "gene",
                                     "sseqid", "pident", "bitscore"]).to_csv(
            a.per_read_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
